#define R_NO_REMAP
#include <Rinternals.h>
#include <R_ext/Arith.h>
#include <R_ext/Lapack.h>
#include <float.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>
#include "core/zag_accumulate.h"
#include "core/zag_cd.h"

/* The workspace is R_alloc memory: it lives on R's heap, is reachable across
 * any allocation the call makes, and is released when the .Call returns.
 * No C heap memory is held across an R allocation. */
static double *zag_ralloc(size_t count, void *owner)
{
    (void)owner;
    return (double *)R_alloc(count, sizeof(double));
}

/* Signal the package's condition class through the R helpers, so the class
 * stack (zuactglm_error_size/data/..., zuactglm_error) is built by the same
 * code the pure-R paths use. */
static void zag_abort(const char *helper, const char *message)
{
    SEXP ns = PROTECT(R_FindNamespace(Rf_mkString("zuactglm")));
    SEXP fun = PROTECT(Rf_findFun(Rf_install(helper), ns));
    SEXP call = PROTECT(Rf_lang2(fun, Rf_mkString(message)));
    Rf_eval(call, ns);
    UNPROTECT(3); /* not reached: the helpers signal */
}

static size_t zag_budget(SEXP budget)
{
    if (Rf_xlength(budget) != 1) zag_abort("abort_data", "budget must be one number");
    double value = 0;
    if (Rf_isReal(budget)) {
        value = REAL(budget)[0];
    } else if (Rf_isInteger(budget)) {
        int raw = INTEGER(budget)[0];
        if (raw == NA_INTEGER) zag_abort("abort_data", "budget must not be NA");
        value = (double)raw;
    } else {
        zag_abort("abort_data", "budget must be a number");
    }
    if (R_IsNA(value) || R_IsNaN(value) || value < 0)
        zag_abort("abort_data", "budget must not be NA, NaN or negative");
    /* (double)SIZE_MAX rounds up to 2^64, which no size_t holds: converting
     * it would be undefined, so it is no limit too (#63). */
    if (isinf(value) || value >= (double)SIZE_MAX) return SIZE_MAX;
    return (size_t)value;
}

/* Build the term table over `rows` rows from one entry per term; pointers
 * borrow the entries' vectors, which stay protected as elements of an
 * argument. A block term's column stride is its row count. */
static zag_term *zag_column_terms(SEXP terms, const int *widths, const int *strides,
                                  const size_t *offsets, R_xlen_t nterms, R_xlen_t rows)
{
    if (!Rf_isVectorList(terms) || Rf_xlength(terms) != nterms)
        zag_abort("abort_data", "each batch has one term entry per term");
    zag_term *table = (zag_term *)R_alloc(nterms, sizeof(zag_term));
    for (R_xlen_t t = 0; t < nterms; ++t) {
        SEXP value = VECTOR_ELT(terms, t);
        zag_term *term = &table[t];
        term->offset = offsets[t];
        term->width = (size_t)widths[t];
        term->stride = strides[t];
        term->linear = NULL;
        term->left = term->right = NULL;
        term->block = NULL;
        term->nrows = (size_t)rows;
        if (term->stride == -2) {
            /* Compared in R_xlen_t and size_t, never cut to int (#63). */
            if (!Rf_isMatrix(value) || !Rf_isReal(value) || (R_xlen_t)Rf_nrows(value) != rows ||
                (size_t)Rf_ncols(value) != term->width)
                zag_abort("abort_data", "a block term is a real matrix with one row per batch row and one column per term width");
            term->block = REAL(value);
        } else if (term->stride == -1) {
            if (!Rf_isReal(value) || Rf_xlength(value) != rows)
                zag_abort("abort_data", "a linear term is one real vector per batch row");
            term->linear = REAL(value);
        } else if (term->stride == 0) {
            if (!Rf_isInteger(value) || Rf_xlength(value) != rows)
                zag_abort("abort_data", "a factor term is one integer level code per batch row");
            term->left = INTEGER(value);
        } else {
            if (!Rf_isVectorList(value) || Rf_xlength(value) != 2 ||
                !Rf_isInteger(VECTOR_ELT(value, 0)) || !Rf_isInteger(VECTOR_ELT(value, 1)) ||
                Rf_xlength(VECTOR_ELT(value, 0)) != rows ||
                Rf_xlength(VECTOR_ELT(value, 1)) != rows)
                zag_abort("abort_data", "an interaction term is a pair of integer level codes per batch row");
            term->left = INTEGER(VECTOR_ELT(value, 0));
            term->right = INTEGER(VECTOR_ELT(value, 1));
        }
    }
    return table;
}

/* Build the term table for one batch: list(terms, weights, responses). */
static const zag_term *zag_batch_terms(SEXP batch, const int *widths,
                                       const int *strides, const size_t *offsets,
                                       R_xlen_t nterms, R_xlen_t *rows_out)
{
    if (Rf_xlength(batch) != 3)
        zag_abort("abort_data", "each batch is a list of terms, weights and responses");
    SEXP terms = VECTOR_ELT(batch, 0), w = VECTOR_ELT(batch, 1), z = VECTOR_ELT(batch, 2);
    if (!Rf_isVectorList(terms) || Rf_xlength(terms) != nterms)
        zag_abort("abort_data", "each batch has one term entry per term");
    if (!Rf_isReal(w) || !Rf_isReal(z) || Rf_xlength(w) != Rf_xlength(z))
        zag_abort("abort_data", "batch weights and responses must be real vectors of equal length");
    R_xlen_t rows = Rf_xlength(w);
    *rows_out = rows;
    return zag_column_terms(terms, widths, strides, offsets, nterms, rows);
}

/* Validate the term layout and return each term's first column; *k_out
 * receives the column count. */
static size_t *zag_layout(SEXP widths, SEXP strides, size_t *k_out)
{
    if (!Rf_isInteger(widths) || !Rf_isInteger(strides) ||
        Rf_xlength(widths) < 1 || Rf_xlength(strides) != Rf_xlength(widths))
        zag_abort("abort_data", "widths and strides must be integer vectors of equal, non-zero length");
    R_xlen_t nterms = Rf_xlength(widths);
    const int *w = INTEGER(widths), *s = INTEGER(strides);
    size_t k = 0;
    size_t *offsets = (size_t *)R_alloc(nterms, sizeof(size_t));
    for (R_xlen_t t = 0; t < nterms; ++t) {
        if (w[t] == NA_INTEGER || s[t] == NA_INTEGER || w[t] < 1 || s[t] < -2)
            zag_abort("abort_data", "widths are positive counts, strides are -2, -1, 0 or positive");
        if (s[t] == -1 && w[t] != 1)
            zag_abort("abort_data", "a linear term has exactly one column");
        if (s[t] > 0 && (size_t)w[t] % (size_t)s[t] != 0)
            zag_abort("abort_data", "an interaction width is a multiple of its stride");
        /* Reachable only where size_t has 32 bits (three widths of INT_MAX).
         * With 64 bits the widths would need more than 2^33 entries, a 32 GB
         * integer vector, before the sum passed SIZE_MAX, so no test on a
         * 64-bit build reaches it; the column cap below is the refusal that
         * R reaches (#90). */
        if ((size_t)w[t] > SIZE_MAX - k)
            zag_abort("abort_size", "the model has too many columns");
        offsets[t] = k;
        k += (size_t)w[t];
    }
    if (k > 1000000u)
        zag_abort("abort_size", "the model has too many columns");
    *k_out = k;
    return offsets;
}

static void zag_threads(SEXP threads)
{
    if (Rf_xlength(threads) != 1 || !Rf_isInteger(threads) || INTEGER(threads)[0] < 1)
        zag_abort("abort_data", "threads must be one positive integer");
    zag_set_threads((unsigned)INTEGER(threads)[0]);
}

static void zag_start(zag_accumulator *state, size_t k, SEXP budget)
{
    size_t limit = zag_budget(budget);
    zag_status status = zag_init(state, k, limit, zag_ralloc, NULL);
    if (status == ZAG_SIZE) {
        char message[200];
        snprintf(message, sizeof message,
                 "the dense workspace for %zu columns and %u threads needs more than the %zu-byte budget",
                 k, zag_get_threads(), limit);
        zag_abort("abort_size", message);
    }
    /* zag_init() returns ZAG_SIZE, ZAG_OK or ZAG_MEMORY, the last only when
     * the allocator returns NULL. R_alloc() never does: it signals R's own
     * error and longjmps instead. So this line is not reached from R; the
     * core's ZAG_MEMORY path is exercised by the ctest alloc-failure sweep
     * (#44, #90). */
    if (status != ZAG_OK) zag_abort("abort_data", "workspace allocation failed");
}

static void zag_add_checked(zag_accumulator *state, const zag_term *terms, size_t nterms,
                            const double *w, const double *z, size_t rows)
{
    if (zag_add(state, terms, nterms, w, z, rows) != ZAG_OK)
        zag_abort("abort_data", "a batch holds a non-finite weight or response, or a level code outside its term");
}

static SEXP zag_equations(const zag_accumulator *state, size_t k)
{
    SEXP hessian = PROTECT(Rf_allocMatrix(REALSXP, (int)k, (int)k));
    SEXP rhs = PROTECT(Rf_allocVector(REALSXP, (R_xlen_t)k));
    zag_finish(state, REAL(hessian), REAL(rhs));
    SEXP out = PROTECT(Rf_allocVector(VECSXP, 2));
    SET_VECTOR_ELT(out, 0, hessian);
    SET_VECTOR_ELT(out, 1, rhs);
    SEXP names = PROTECT(Rf_allocVector(STRSXP, 2));
    SET_STRING_ELT(names, 0, Rf_mkChar("hessian"));
    SET_STRING_ELT(names, 1, Rf_mkChar("rhs"));
    Rf_setAttrib(out, R_NamesSymbol, names);
    UNPROTECT(4);
    return out;
}

SEXP zag_accumulate(SEXP widths, SEXP strides, SEXP batches, SEXP budget, SEXP threads)
{
    zag_threads(threads);
    size_t k;
    const size_t *offsets = zag_layout(widths, strides, &k);
    if (!Rf_isVectorList(batches))
        zag_abort("abort_data", "batches must be a list");
    R_xlen_t nterms = Rf_xlength(widths);
    const int *w = INTEGER(widths), *s = INTEGER(strides);
    zag_accumulator state;
    zag_start(&state, k, budget);

    R_xlen_t nbatches = Rf_xlength(batches);
    for (R_xlen_t b = 0; b < nbatches; ++b) {
        R_xlen_t rows;
        SEXP batch = VECTOR_ELT(batches, b);
        const zag_term *terms = zag_batch_terms(batch, w, s, offsets, nterms, &rows);
        zag_add_checked(&state, terms, (size_t)nterms, REAL(VECTOR_ELT(batch, 1)),
                        REAL(VECTOR_ELT(batch, 2)), (size_t)rows);
    }
    return zag_equations(&state, k);
}

/* The same equations over one set of columns read in consecutive batches of
 * batch_rows rows. Each batch is a window onto the columns, added through
 * zag_add exactly as a batch list of the same cut would be, so the result
 * equals zag_accumulate's on the cut batches to the bit, and is the same
 * at any batch size (D6, D7); no batch is copied. */
SEXP zag_accumulate_rows(SEXP widths, SEXP strides, SEXP cols, SEXP weights, SEXP responses,
                         SEXP batch_rows, SEXP budget, SEXP threads)
{
    zag_threads(threads);
    size_t k;
    const size_t *offsets = zag_layout(widths, strides, &k);
    if (!Rf_isReal(weights) || !Rf_isReal(responses) ||
        Rf_xlength(weights) != Rf_xlength(responses))
        zag_abort("abort_data", "batch weights and responses must be real vectors of equal length");
    if (Rf_xlength(batch_rows) != 1 || !Rf_isInteger(batch_rows) ||
        INTEGER(batch_rows)[0] == NA_INTEGER || INTEGER(batch_rows)[0] < 1)
        zag_abort("abort_data", "batch_rows must be one positive integer");
    R_xlen_t nterms = Rf_xlength(widths);
    R_xlen_t rows = Rf_xlength(weights);
    const zag_term *all = zag_column_terms(cols, INTEGER(widths), INTEGER(strides), offsets,
                                           nterms, rows);
    zag_accumulator state;
    zag_start(&state, k, budget);

    zag_term *window = (zag_term *)R_alloc(nterms, sizeof(zag_term));
    size_t step = (size_t)INTEGER(batch_rows)[0];
    const double *w = REAL(weights), *z = REAL(responses);
    for (size_t start = 0; start < (size_t)rows; start += step) {
        size_t len = (size_t)rows - start < step ? (size_t)rows - start : step;
        for (R_xlen_t t = 0; t < nterms; ++t) {
            window[t] = all[t];
            if (all[t].linear) window[t].linear = all[t].linear + start;
            if (all[t].left) window[t].left = all[t].left + start;
            if (all[t].right) window[t].right = all[t].right + start;
            if (all[t].block) window[t].block = all[t].block + start;
        }
        zag_add_checked(&state, window, (size_t)nterms, w + start, z + start, len);
    }
    return zag_equations(&state, k);
}

/* The linear predictor base + X beta over one set of columns (see zag_eta
 * in core/zag_accumulate.h), on up to `threads` threads with the same
 * result at any count. */
SEXP zag_eta_rows(SEXP widths, SEXP strides, SEXP cols, SEXP beta, SEXP base, SEXP threads)
{
    zag_threads(threads);
    size_t k;
    const size_t *offsets = zag_layout(widths, strides, &k);
    if (!Rf_isReal(beta) || Rf_xlength(beta) != (R_xlen_t)k)
        zag_abort("abort_data", "beta must be one real per coefficient");
    if (!Rf_isReal(base))
        zag_abort("abort_data", "the base of the linear predictor must be a real vector");
    R_xlen_t nterms = Rf_xlength(widths);
    R_xlen_t rows = Rf_xlength(base);
    const zag_term *terms = zag_column_terms(cols, INTEGER(widths), INTEGER(strides), offsets,
                                             nterms, rows);
    SEXP eta = PROTECT(Rf_allocVector(REALSXP, rows));
    zag_status status = zag_eta(terms, (size_t)nterms, REAL(beta), REAL(base), REAL(eta),
                                (size_t)rows);
    if (status != ZAG_OK) {
        UNPROTECT(1);
        zag_abort("abort_data", "a level code lies outside its term");
    }
    UNPROTECT(1);
    return eta;
}

/* IRLS quantities of the families the engine computes here, both with the
 * log link: 1 Poisson, 2 Gamma (act_family_code() in R/engine.R picks
 * them, #39). Each value is formed as the family's R functions form it,
 * one operation at a time, so the results equal theirs to the bit
 * (tests/testthat/test-family-c.R): linkinv and mu.eta are
 * pmax(exp(eta), .Machine$double.eps), the variance is mu or mu^2 (x * x
 * in R), log is R's (log of a positive number, -Inf at zero, NaN below).
 * A product that the R code then adds to something is stored in a loop of
 * its own first, so that no compiler fuses the two into one multiply-add.
 * Rows are independent, so the threads split them by block without
 * changing a value (D7). */

static int zag_family_code(SEXP code)
{
    if (Rf_xlength(code) != 1 || !Rf_isInteger(code) ||
        (INTEGER(code)[0] != 1 && INTEGER(code)[0] != 2))
        zag_abort("abort_data", "the family code must be 1 (Poisson) or 2 (Gamma)");
    return INTEGER(code)[0];
}

static const double *zag_family_vector(SEXP x, R_xlen_t n, const char *message)
{
    if (!Rf_isReal(x) || Rf_xlength(x) != n) zag_abort("abort_data", message);
    return REAL(x);
}

static double zag_r_log(double x)
{
    return x > 0 ? log(x) : (x == 0 ? R_NegInf : R_NaN);
}

static size_t zag_family_blocks(R_xlen_t n)
{
    return ((size_t)n + ZAG_BLOCK_ROWS - 1) / ZAG_BLOCK_ROWS;
}

SEXP zag_family_mu(SEXP code, SEXP eta, SEXP threads)
{
    zag_family_code(code);
    zag_threads(threads);
    if (!Rf_isReal(eta)) zag_abort("abort_data", "eta must be a real vector");
    R_xlen_t n = Rf_xlength(eta);
    SEXP mu = PROTECT(Rf_allocVector(REALSXP, n));
    const double *e = REAL(eta);
    double *m = REAL(mu);
    size_t nblocks = zag_family_blocks(n);
#ifdef _OPENMP
    unsigned nt = zag_get_threads();
#pragma omp parallel for num_threads((int)nt) schedule(static) if (nt > 1 && nblocks > 1)
#endif
    for (size_t b = 0; b < nblocks; ++b) {
        size_t end = (b + 1) * ZAG_BLOCK_ROWS < (size_t)n ? (b + 1) * ZAG_BLOCK_ROWS : (size_t)n;
        for (size_t r = b * ZAG_BLOCK_ROWS; r < end; ++r) {
            double v = exp(e[r]);
            m[r] = DBL_EPSILON > v ? DBL_EPSILON : v;
        }
    }
    UNPROTECT(1);
    return mu;
}

/* Working weights wk * mu_eta^2 / variance(mu) and responses
 * eta + (y - mu) / mu_eta - offset, with mu_eta = mu under the log link. */
SEXP zag_family_wz(SEXP code, SEXP y, SEXP wk, SEXP offset, SEXP eta, SEXP mu, SEXP threads)
{
    int c = zag_family_code(code);
    zag_threads(threads);
    if (!Rf_isReal(eta)) zag_abort("abort_data", "eta must be a real vector");
    R_xlen_t n = Rf_xlength(eta);
    const char *message = "y, weights, offset and mu must be real vectors as long as eta";
    const double *yv = zag_family_vector(y, n, message), *wv = zag_family_vector(wk, n, message);
    const double *ov = zag_family_vector(offset, n, message), *mv = zag_family_vector(mu, n, message);
    const double *ev = REAL(eta);
    SEXP out = PROTECT(Rf_allocVector(VECSXP, 2));
    SEXP w = Rf_allocVector(REALSXP, n);
    SET_VECTOR_ELT(out, 0, w);
    SEXP z = Rf_allocVector(REALSXP, n);
    SET_VECTOR_ELT(out, 1, z);
    double *wo = REAL(w), *zo = REAL(z);
    size_t nblocks = zag_family_blocks(n);
#ifdef _OPENMP
    unsigned nt = zag_get_threads();
#pragma omp parallel for num_threads((int)nt) schedule(static) if (nt > 1 && nblocks > 1)
#endif
    for (size_t b = 0; b < nblocks; ++b) {
        size_t end = (b + 1) * ZAG_BLOCK_ROWS < (size_t)n ? (b + 1) * ZAG_BLOCK_ROWS : (size_t)n;
        for (size_t r = b * ZAG_BLOCK_ROWS; r < end; ++r) {
            double me = mv[r];
            double var = c == 1 ? me : me * me;
            double sq = me * me;
            double t = wv[r] * sq;
            wo[r] = t / var;
            double d = yv[r] - me;
            double q = d / me;
            double s = ev[r] + q;
            zo[r] = s - ov[r];
        }
    }
    UNPROTECT(1);
    return out;
}

/* The family's dev.resids(y, mu, wt), row by row; R sums them. */
SEXP zag_family_dev(SEXP code, SEXP y, SEXP mu, SEXP wt, SEXP threads)
{
    int c = zag_family_code(code);
    zag_threads(threads);
    if (!Rf_isReal(mu)) zag_abort("abort_data", "mu must be a real vector");
    R_xlen_t n = Rf_xlength(mu);
    const char *message = "y and weights must be real vectors as long as mu";
    const double *yv = zag_family_vector(y, n, message), *wv = zag_family_vector(wt, n, message);
    const double *mv = REAL(mu);
    SEXP dev = PROTECT(Rf_allocVector(REALSXP, n));
    double *dv = REAL(dev);
    size_t nblocks = zag_family_blocks(n);
#ifdef _OPENMP
    unsigned nt = zag_get_threads();
#pragma omp parallel for num_threads((int)nt) schedule(static) if (nt > 1 && nblocks > 1)
#endif
    for (size_t b = 0; b < nblocks; ++b) {
        size_t start = b * ZAG_BLOCK_ROWS;
        size_t end = start + ZAG_BLOCK_ROWS < (size_t)n ? start + ZAG_BLOCK_ROWS : (size_t)n;
        if (c == 1) {
            /* 2 * (wt * (y * log(y / mu) - (y - mu))) where y > 0, else
             * 2 * (mu * wt); the product y * log(y / mu) first. */
            double ylog[ZAG_BLOCK_ROWS];
            for (size_t r = start; r < end; ++r)
                ylog[r - start] = yv[r] > 0 ? yv[r] * zag_r_log(yv[r] / mv[r]) : 0;
            for (size_t r = start; r < end; ++r) {
                double v;
                if (yv[r] > 0) {
                    double d = yv[r] - mv[r];
                    double e = ylog[r - start] - d;
                    v = wv[r] * e;
                } else {
                    v = mv[r] * wv[r];
                }
                dv[r] = 2 * v;
            }
        } else {
            /* -2 * wt * (log(ifelse(y == 0, 1, y / mu)) - (y - mu) / mu) */
            for (size_t r = start; r < end; ++r) {
                double q = yv[r] == 0 ? 1 : yv[r] / mv[r];
                double l = zag_r_log(q);
                double d = (yv[r] - mv[r]) / mv[r];
                double e = l - d;
                double f = -2 * wv[r];
                dv[r] = f * e;
            }
        }
    }
    UNPROTECT(1);
    return dev;
}

/* The small dense products of an IRLS step, in plain loops on the calling
 * thread rather than through R's %*% (#39): a multi-threaded BLAS keeps
 * its worker threads spinning for a while after each call, and on the
 * fit's cores they competed with the accumulation's threads and slowed
 * the serial steps between. Every sum runs over its index in order from
 * zero, so a product is the same on every run of one build. */
static const double *zag_square(SEXP x, R_xlen_t k, const char *message)
{
    if (!Rf_isMatrix(x) || !Rf_isReal(x) || (R_xlen_t)Rf_nrows(x) != k ||
        (R_xlen_t)Rf_ncols(x) != k)
        zag_abort("abort_data", message);
    return REAL(x);
}

/* t(M) %*% H %*% M, exactly symmetric, and t(M) %*% g. */
SEXP zag_map_quadratic(SEXP map, SEXP hessian, SEXP rhs)
{
    if (!Rf_isReal(rhs)) zag_abort("abort_data", "the gradient must be a real vector");
    R_xlen_t k = Rf_xlength(rhs);
    const char *message = "the map and the Hessian must be real square matrices matching the gradient";
    const double *m = zag_square(map, k, message), *h = zag_square(hessian, k, message);
    const double *g = REAL(rhs);
    size_t n = (size_t)k;
    double *hm = (double *)R_alloc(n * n > 0 ? n * n : 1, sizeof(double));
    SEXP out = PROTECT(Rf_allocVector(VECSXP, 2));
    SEXP q = Rf_allocMatrix(REALSXP, (int)k, (int)k);
    SET_VECTOR_ELT(out, 0, q);
    SEXP v = Rf_allocVector(REALSXP, k);
    SET_VECTOR_ELT(out, 1, v);
    double *qo = REAL(q), *vo = REAL(v);
    /* hm = H M, column by column; a zero of M adds nothing. */
    for (size_t j = 0; j < n; ++j) {
        double *col = hm + j * n;
        for (size_t i = 0; i < n; ++i) col[i] = 0;
        for (size_t l = 0; l < n; ++l) {
            double f = m[l + j * n];
            if (f == 0) continue;
            const double *hl = h + l * n;
            for (size_t i = 0; i < n; ++i) {
                double p = hl[i] * f;
                col[i] = col[i] + p;
            }
        }
    }
    for (size_t j = 0; j < n; ++j) {
        for (size_t i = 0; i <= j; ++i) {
            const double *mi = m + i * n, *hmj = hm + j * n;
            double s = 0;
            for (size_t l = 0; l < n; ++l) {
                double p = mi[l] * hmj[l];
                s = s + p;
            }
            qo[i + j * n] = qo[j + i * n] = s;
        }
        const double *mj = m + j * n;
        double s = 0;
        for (size_t l = 0; l < n; ++l) {
            double p = mj[l] * g[l];
            s = s + p;
        }
        vo[j] = s;
    }
    UNPROTECT(1);
    return out;
}

/* A %*% x for a square A. */
SEXP zag_matvec(SEXP a, SEXP x)
{
    if (!Rf_isReal(x)) zag_abort("abort_data", "the vector must be real");
    R_xlen_t k = Rf_xlength(x);
    const double *av = zag_square(a, k, "the matrix must be real, square and match the vector");
    const double *xv = REAL(x);
    SEXP y = PROTECT(Rf_allocVector(REALSXP, k));
    double *yo = REAL(y);
    size_t n = (size_t)k;
    for (size_t i = 0; i < n; ++i) yo[i] = 0;
    for (size_t j = 0; j < n; ++j) {
        double f = xv[j];
        const double *aj = av + j * n;
        for (size_t i = 0; i < n; ++i) {
            double p = aj[i] * f;
            yo[i] = yo[i] + p;
        }
    }
    UNPROTECT(1);
    return y;
}

/* Solve H beta = rhs for the SPD Hessian H, in place via LAPACK's Cholesky
 * factorisation on the main thread (never inside the threaded outer step).
 * Returns the solution vector; a non-positive-definite H signals
 * zuactglm_error_converge. */
SEXP zag_solve(SEXP hessian, SEXP rhs)
{
    if (!Rf_isMatrix(hessian) || !Rf_isReal(hessian) || !Rf_isReal(rhs))
        zag_abort("abort_data", "zag_solve needs a real matrix and vector");
    R_xlen_t k = Rf_xlength(rhs);
    if ((R_xlen_t)Rf_nrows(hessian) != k || (R_xlen_t)Rf_ncols(hessian) != k)
        zag_abort("abort_data", "zag_solve needs a square matrix matching the vector");
    SEXP h = PROTECT(Rf_duplicate(hessian));
    SEXP b = PROTECT(Rf_duplicate(rhs));
    La_INT n = (La_INT)k, nrhs = 1, info = 0;
    F77_CALL(dposv)("U", &n, &nrhs, REAL(h), &n, REAL(b), &n, &info, 1);
    if (info != 0) {
        UNPROTECT(2);
        zag_abort("abort_converge", "the weighted Hessian is not positive definite");
    }
    UNPROTECT(2);
    return b;
}

static double *zag_real_vector(SEXP x, R_xlen_t k, const char *what)
{
    if (!Rf_isReal(x) || Rf_xlength(x) != k)
        zag_abort("abort_data", what);
    return REAL(x);
}

/* One penalised inner step: coordinate descent on (H + Q) beta = rhs with
 * per-coordinate lasso weights, ridge weights and box bounds. Q is an
 * optional extra quadratic penalty matrix (NULL for none); start is the
 * starting point (NULL for zero). Returns list(beta =, kkt =, converged =,
 * sweeps =); converged is FALSE when maxit sweeps ran without a step below
 * tol, which the caller signals as non-convergence (D12, #37). */
SEXP zag_inner(SEXP hessian, SEXP rhs, SEXP quad, SEXP lasso, SEXP ridge, SEXP lo, SEXP hi,
               SEXP maxit, SEXP tol, SEXP start)
{
    if (!Rf_isMatrix(hessian) || !Rf_isReal(hessian) || !Rf_isReal(rhs))
        zag_abort("abort_data", "zag_inner needs a real matrix and vector");
    R_xlen_t k = Rf_xlength(rhs);
    if ((R_xlen_t)Rf_nrows(hessian) != k || (R_xlen_t)Rf_ncols(hessian) != k)
        zag_abort("abort_data", "zag_inner needs a square matrix matching the vector");
    double *quad_data = NULL;
    if (!Rf_isNull(quad)) {
        if (!Rf_isMatrix(quad) || !Rf_isReal(quad) || (R_xlen_t)Rf_nrows(quad) != k ||
            (R_xlen_t)Rf_ncols(quad) != k)
            zag_abort("abort_data", "quad must be NULL or a square real matrix matching the Hessian");
        quad_data = REAL(quad);
    }
    if (Rf_xlength(maxit) != 1 || !Rf_isInteger(maxit) || INTEGER(maxit)[0] < 1)
        zag_abort("abort_data", "maxit must be a positive integer");
    if (Rf_xlength(tol) != 1 || !Rf_isReal(tol) || !R_FINITE(REAL(tol)[0]) || REAL(tol)[0] <= 0)
        zag_abort("abort_data", "tol must be a positive number");
    double *la = zag_real_vector(lasso, k, "lasso weights must be one real per coefficient");
    double *ri = zag_real_vector(ridge, k, "ridge weights must be one real per coefficient");
    double *lob = zag_real_vector(lo, k, "lower bounds must be one real per coefficient");
    double *hib = zag_real_vector(hi, k, "upper bounds must be one real per coefficient");
    for (R_xlen_t j = 0; j < k; ++j)
        if (!R_FINITE(la[j]) || !R_FINITE(ri[j]) || la[j] < 0 || ri[j] < 0 ||
            ISNAN(lob[j]) || ISNAN(hib[j]) || lob[j] > hib[j])
            zag_abort("abort_data", "penalty weights are non-negative and bounds are ordered");
    double *st = NULL;
    if (!Rf_isNull(start)) {
        st = zag_real_vector(start, k, "start must be NULL or one real per coefficient");
        for (R_xlen_t j = 0; j < k; ++j)
            if (!R_FINITE(st[j]))
                zag_abort("abort_data", "start must be finite");
    }

    double *h = REAL(hessian);
    if (quad_data) {
        double *merged = (double *)R_alloc((size_t)k * (size_t)k, sizeof(double));
        for (R_xlen_t j = 0; j < k * k; ++j) merged[j] = h[j] + quad_data[j];
        h = merged;
    }
    SEXP beta = PROTECT(Rf_allocVector(REALSXP, k));
    SEXP r = PROTECT(Rf_allocVector(REALSXP, k));
    double *scale = (double *)R_alloc((size_t)k, sizeof(double));
    if (st)
        memcpy(REAL(beta), st, (size_t)k * sizeof(double));
    else
        memset(REAL(beta), 0, (size_t)k * sizeof(double));
    size_t sweeps = 0;
    int converged = 0;
    zag_hessian store = {(size_t)k, h};
    double kkt = zag_cd(&store, REAL(rhs), la, ri, lob, hib,
                       REAL(beta), REAL(r), scale, (size_t)INTEGER(maxit)[0], REAL(tol)[0],
                       &sweeps, &converged);
    SEXP out = PROTECT(Rf_allocVector(VECSXP, 4));
    SET_VECTOR_ELT(out, 0, beta);
    SET_VECTOR_ELT(out, 1, Rf_ScalarReal(kkt));
    SET_VECTOR_ELT(out, 2, Rf_ScalarLogical(converged));
    SET_VECTOR_ELT(out, 3, Rf_ScalarInteger((int)sweeps));
    SEXP names = PROTECT(Rf_allocVector(STRSXP, 4));
    SET_STRING_ELT(names, 0, Rf_mkChar("beta"));
    SET_STRING_ELT(names, 1, Rf_mkChar("kkt"));
    SET_STRING_ELT(names, 2, Rf_mkChar("converged"));
    SET_STRING_ELT(names, 3, Rf_mkChar("sweeps"));
    Rf_setAttrib(out, R_NamesSymbol, names);
    UNPROTECT(4);
    return out;
}

/* OpenMP availability and thread counts, for zuactglm_info() and the
 * threads = argument. */
SEXP zag_thread_info(void)
{
    SEXP out = PROTECT(Rf_allocVector(VECSXP, 3));
    SET_VECTOR_ELT(out, 0, Rf_ScalarLogical(zag_openmp_available()));
    SET_VECTOR_ELT(out, 1, Rf_ScalarInteger((int)zag_omp_max_threads()));
    SET_VECTOR_ELT(out, 2, Rf_ScalarInteger((int)zag_get_threads()));
    SEXP names = PROTECT(Rf_allocVector(STRSXP, 3));
    SET_STRING_ELT(names, 0, Rf_mkChar("openmp"));
    SET_STRING_ELT(names, 1, Rf_mkChar("omp_max_threads"));
    SET_STRING_ELT(names, 2, Rf_mkChar("threads"));
    Rf_setAttrib(out, R_NamesSymbol, names);
    UNPROTECT(2);
    return out;
}

/* FNV-1a-64 over a list of numeric, integer or logical vectors: per vector a
 * type byte (its SEXPTYPE), its length as eight little-endian bytes, then
 * its values' little-endian bytes (IEEE-754 doubles, 32-bit integers), the
 * same stream on every platform. The fit's fingerprint of its training
 * design, compared by act_refit() (#74). Returns 16 lower-case hex digits. */
SEXP zag_hash(SEXP parts)
{
    if (TYPEOF(parts) != VECSXP) zag_abort("abort_data", "zag_hash needs a list");
    uint64_t h = 0xcbf29ce484222325ULL;
    const uint64_t prime = 0x100000001b3ULL;
    R_xlen_t np = Rf_xlength(parts);
    for (R_xlen_t p = 0; p < np; ++p) {
        SEXP x = VECTOR_ELT(parts, p);
        int type = TYPEOF(x);
        if (type != REALSXP && type != INTSXP && type != LGLSXP)
            zag_abort("abort_data", "zag_hash needs numeric, integer or logical vectors");
        R_xlen_t n = Rf_xlength(x);
        h ^= (uint64_t)(type & 0xff);
        h *= prime;
        uint64_t len = (uint64_t)n;
        for (int b = 0; b < 8; ++b) {
            h ^= (len >> (8 * b)) & 0xffU;
            h *= prime;
        }
        if (type == REALSXP) {
            const double *v = REAL(x);
            for (R_xlen_t i = 0; i < n; ++i) {
                uint64_t u;
                memcpy(&u, v + i, sizeof u);
                for (int b = 0; b < 8; ++b) {
                    h ^= (u >> (8 * b)) & 0xffU;
                    h *= prime;
                }
            }
        } else {
            const int *v = type == INTSXP ? INTEGER(x) : LOGICAL(x);
            for (R_xlen_t i = 0; i < n; ++i) {
                uint32_t u;
                memcpy(&u, v + i, sizeof u);
                for (int b = 0; b < 4; ++b) {
                    h ^= (u >> (8 * b)) & 0xffU;
                    h *= prime;
                }
            }
        }
    }
    char buf[17];
    snprintf(buf, sizeof buf, "%016llx", (unsigned long long)h);
    return Rf_mkString(buf);
}

/* The cross-validation fold of each group key (#107, D20): FNV-1a-64 over
 * the key's bytes (act_folds() passes its canonical UTF-8 text), its high
 * and low 32 bits xor-ed so that every bit of the hash reaches the low ones
 * (a multiply by the odd FNV prime leaves bit i of the state depending on
 * bits 0..i alone), then mod k, plus 1. Integer arithmetic, so the fold is
 * the same on every platform. */
SEXP zag_key_folds(SEXP keys, SEXP k)
{
    if (TYPEOF(keys) != STRSXP) zag_abort("abort_data", "zag_key_folds needs a character vector");
    if (TYPEOF(k) != INTSXP || Rf_xlength(k) != 1 || INTEGER(k)[0] == NA_INTEGER ||
        INTEGER(k)[0] < 1)
        zag_abort("abort_data", "zag_key_folds needs one positive integer k");
    const uint32_t kk = (uint32_t)INTEGER(k)[0];
    const uint64_t prime = 0x100000001b3ULL;
    R_xlen_t n = Rf_xlength(keys);
    SEXP out = PROTECT(Rf_allocVector(INTSXP, n));
    int *o = INTEGER(out);
    for (R_xlen_t i = 0; i < n; ++i) {
        SEXP s = STRING_ELT(keys, i);
        const unsigned char *c = (const unsigned char *)CHAR(s);
        R_xlen_t len = Rf_xlength(s);
        uint64_t h = 0xcbf29ce484222325ULL;
        for (R_xlen_t b = 0; b < len; ++b) {
            h ^= (uint64_t)c[b];
            h *= prime;
        }
        uint32_t folded = (uint32_t)(h >> 32) ^ (uint32_t)(h & 0xffffffffU);
        o[i] = (int)(folded % kk) + 1;
    }
    UNPROTECT(1);
    return out;
}
