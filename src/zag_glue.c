#define R_NO_REMAP
#include <Rinternals.h>
#include <R_ext/Arith.h>
#include <R_ext/Lapack.h>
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
    if (isinf(value) || value > (double)SIZE_MAX) return SIZE_MAX;
    return (size_t)value;
}

/* Build the term table for one batch; pointers borrow the batch's vectors,
 * which stay protected as elements of the batches argument. */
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
            if (!Rf_isMatrix(value) || !Rf_isReal(value) || Rf_nrows(value) != (int)rows ||
                Rf_ncols(value) != (int)term->width)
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
    *rows_out = rows;
    return table;
}

SEXP zag_accumulate(SEXP widths, SEXP strides, SEXP batches, SEXP budget, SEXP threads)
{
    if (Rf_xlength(threads) != 1 || !Rf_isInteger(threads) || INTEGER(threads)[0] < 1)
        zag_abort("abort_data", "threads must be one positive integer");
    zag_set_threads((unsigned)INTEGER(threads)[0]);
    if (!Rf_isInteger(widths) || !Rf_isInteger(strides) ||
        Rf_xlength(widths) < 1 || Rf_xlength(strides) != Rf_xlength(widths))
        zag_abort("abort_data", "widths and strides must be integer vectors of equal, non-zero length");
    if (!Rf_isVectorList(batches))
        zag_abort("abort_data", "batches must be a list");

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
        if ((size_t)w[t] > SIZE_MAX - k)
            zag_abort("abort_size", "the model has too many columns");
        offsets[t] = k;
        k += (size_t)w[t];
    }
    if (k > 1000000u)
        zag_abort("abort_size", "the model has too many columns");

    size_t limit = zag_budget(budget);
    zag_accumulator state;
    zag_status status = zag_init(&state, k, limit, zag_ralloc, NULL);
    if (status == ZAG_SIZE) {
        char message[200];
        snprintf(message, sizeof message,
                 "the dense workspace for %zu columns and %u threads needs more than the %zu-byte budget",
                 k, zag_get_threads(), limit);
        zag_abort("abort_size", message);
    }
    if (status != ZAG_OK) zag_abort("abort_data", "workspace allocation failed");

    R_xlen_t nbatches = Rf_xlength(batches);
    for (R_xlen_t b = 0; b < nbatches; ++b) {
        R_xlen_t rows;
        SEXP batch = VECTOR_ELT(batches, b);
        const zag_term *terms = zag_batch_terms(batch, w, s, offsets, nterms, &rows);
        if (zag_add(&state, terms, (size_t)nterms, REAL(VECTOR_ELT(batch, 1)),
                    REAL(VECTOR_ELT(batch, 2)), (size_t)rows) != ZAG_OK)
            zag_abort("abort_data", "a batch holds a non-finite weight or response, or a level code outside its term");
    }

    SEXP hessian = PROTECT(Rf_allocMatrix(REALSXP, (int)k, (int)k));
    SEXP rhs = PROTECT(Rf_allocVector(REALSXP, (R_xlen_t)k));
    zag_finish(&state, REAL(hessian), REAL(rhs));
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

/* Solve H beta = rhs for the SPD Hessian H, in place via LAPACK's Cholesky
 * factorisation on the main thread (never inside the threaded outer step).
 * Returns the solution vector; a non-positive-definite H signals
 * zuactglm_error_converge. */
SEXP zag_solve(SEXP hessian, SEXP rhs)
{
    if (!Rf_isMatrix(hessian) || !Rf_isReal(hessian) || !Rf_isReal(rhs))
        zag_abort("abort_data", "zag_solve needs a real matrix and vector");
    R_xlen_t k = Rf_xlength(rhs);
    if (Rf_nrows(hessian) != (int)k || Rf_ncols(hessian) != (int)k)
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
    if (Rf_nrows(hessian) != (int)k || Rf_ncols(hessian) != (int)k)
        zag_abort("abort_data", "zag_inner needs a square matrix matching the vector");
    double *quad_data = NULL;
    if (!Rf_isNull(quad)) {
        if (!Rf_isMatrix(quad) || !Rf_isReal(quad) || Rf_nrows(quad) != (int)k || Rf_ncols(quad) != (int)k)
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
            R_IsNA(lob[j]) || R_IsNA(hib[j]) || lob[j] > hib[j])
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
    if (st)
        memcpy(REAL(beta), st, (size_t)k * sizeof(double));
    else
        memset(REAL(beta), 0, (size_t)k * sizeof(double));
    size_t sweeps = 0;
    int converged = 0;
    double kkt = zag_cd((size_t)k, h, REAL(rhs), la, ri, lob, hib,
                       REAL(beta), REAL(r), (size_t)INTEGER(maxit)[0], REAL(tol)[0],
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
