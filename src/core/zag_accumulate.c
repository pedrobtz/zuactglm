#include "zag_accumulate.h"
#include <math.h>
#include <stdint.h>
#include <string.h>

#ifdef _OPENMP
#include <omp.h>
#endif

static unsigned zag_nthreads = 1;

static size_t scratch_entries(size_t k)
{
    return k > ZAG_SCRATCH ? k : ZAG_SCRATCH;
}

void zag_set_threads(unsigned n)
{
    zag_nthreads = n < 1 ? 1 : (n > ZAG_MAX_THREADS ? ZAG_MAX_THREADS : n);
}

unsigned zag_get_threads(void) { return zag_nthreads; }

int zag_openmp_available(void)
{
#ifdef _OPENMP
    return 1;
#else
    return 0;
#endif
}

unsigned zag_omp_max_threads(void)
{
#ifdef _OPENMP
    return (unsigned)omp_get_max_threads();
#else
    return 1u;
#endif
}

zag_status zag_hessian_bytes(size_t k, size_t *bytes)
{
    const size_t cells = SIZE_MAX / sizeof(double);
    *bytes = 0;
    /* Two packed triangles plus a full column-major matrix:
     * k*(k+1) + k*k = k*(2*k+1). Divide before multiplying. */
    if (k == 0 || k > cells || k > (cells / k - 1) / 2) return ZAG_SIZE;
    *bytes = k * (2 * k + 1) * sizeof(double);
    return ZAG_OK;
}

/* The workspace of nt threads in doubles, cells0 * (nt + 2) + scratch * nt,
 * in *cells; 0 when its bytes would not fit a size_t, so that a C caller's
 * large k and thread count never wrap to a small request (#63). */
static int workspace_cells(size_t cells0, size_t scratch, unsigned nt, size_t *cells)
{
    const size_t limit = SIZE_MAX / sizeof(double);
    if (cells0 > limit / ((size_t)nt + 2)) return 0;
    size_t blocks = cells0 * ((size_t)nt + 2);
    if (scratch > limit / nt) return 0;
    size_t rows = scratch * nt;
    if (blocks > limit - rows) return 0;
    *cells = blocks + rows;
    return 1;
}

zag_status zag_init(zag_accumulator *state, size_t k, size_t budget,
                    zag_alloc allocate, void *owner)
{
    size_t bytes;
    *state = (zag_accumulator){0};
    if (zag_hessian_bytes(k, &bytes) != ZAG_OK || bytes > budget)
        return ZAG_SIZE;
    size_t packed = k * (k + 1) / 2;
    /* One block buffer, the packed triangle and the right-hand side, and
     * one thread's row scratch, each followed by its guard cells. */
    size_t cells0 = packed + k + ZAG_GUARD;
    size_t scratch = 4 * scratch_entries(k) + k + ZAG_TRASH + ZAG_GUARD;
    /* Workspace: the running total, one block buffer per thread, one partial
     * block, then each thread's row scratch. The thread count is capped by
     * the memory budget (D13), and so is one too large for a size_t. */
    unsigned nt = zag_nthreads;
    size_t cells = 0;
    while (nt > 1 && (!workspace_cells(cells0, scratch, nt, &cells) ||
                      cells > budget / sizeof(double)))
        nt--;
    if (!workspace_cells(cells0, scratch, nt, &cells)) return ZAG_SIZE;
    zag_nthreads = nt;
    double *workspace = allocate(cells, owner);
    if (!workspace) return ZAG_MEMORY;
    memset(workspace, 0, cells * sizeof(double));
    *state = (zag_accumulator){k, packed, 0, 0, nt, workspace};
    return ZAG_OK;
}

static int valid_term(const zag_term *term, size_t rows)
{
    if (term->stride == -2) {
        for (size_t r = 0; r < rows; ++r)
            for (size_t c = 0; c < term->width; ++c)
                if (!isfinite(term->block[r + c * term->nrows])) return 0;
        return 1;
    }
    for (size_t r = 0; r < rows; ++r) {
        if (term->stride == -1) {
            if (!isfinite(term->linear[r])) return 0;
        } else if (term->stride == 0) {
            if ((size_t)term->left[r] > term->width) return 0;
        } else {
            if ((size_t)term->left[r] > term->width / (size_t)term->stride ||
                (unsigned int)term->right[r] > (unsigned int)term->stride)
                return 0;
        }
    }
    return 1;
}

/* Local non-reference index plus the term offset, or SIZE_MAX for the base.
 * Block terms (-2) have no single active column and return SIZE_MAX. */
static size_t column_index(const zag_term *t, size_t row)
{
    if (t->stride == -2) return SIZE_MAX;
    if (t->stride == -1) return t->offset;
    int left = t->left[row];
    if (left == 0) return SIZE_MAX;
    if (t->stride == 0) return t->offset + (size_t)(left - 1);
    int right = t->right[row];
    if (right == 0) return SIZE_MAX;
    return t->offset + (size_t)(left - 1) * (size_t)t->stride + (size_t)(right - 1);
}

static double term_value(const zag_term *t, size_t row)
{
    return t->linear ? t->linear[row] : 1.0;
}

static size_t triangle_start(size_t column)
{
    return column * (column + 1) / 2;
}

/* Terms whose active column is computed once per row run: a numeric column,
 * a factor or an interaction with at least one column. */
static int listed(const zag_term *t)
{
    return t->stride != -2 && t->width > 0;
}

/* Rows are taken in runs short enough that the run's row data fit the
 * thread's scratch of 4 * scratch_entries(k) cells: for each listed term the
 * active column (SIZE_MAX at the base), its triangle start, the value and the
 * weighted value, and for each block column the weighted value. A term pair
 * owns its cells, so any loop order that visits a cell's rows in row order
 * gives the same sums. Within a run the loops go row by row over every pair
 * with a later term, so the chains of additions of different cells overlap
 * (#39). A row at a base level adds to a trash cell that is never read,
 * rather than branching. Products are formed as in R: w * x, times the other
 * value. A zero block value makes w * x zero, so its products add zero and
 * leave the sums unchanged. Zero-width terms have no column and add nothing. */
static void add_rows(double *block, size_t packed, const zag_term *terms,
                     size_t nterms, const double *w, const double *z,
                     size_t start, size_t end, double *scratch, double *trash,
                     size_t entries)
{
    const size_t mask = ZAG_TRASH - 1;
    size_t nlisted = 0, wide = 0;
    for (size_t t = 0; t < nterms; ++t) {
        if (listed(&terms[t])) nlisted++;
        else if (terms[t].stride == -2) wide += terms[t].width;
    }
    /* 4 * nlisted + wide <= 4 * k <= 4 * entries, so a run holds a row. */
    size_t per_row = 4 * nlisted + wide;
    size_t run = per_row ? 4 * entries / per_row : ZAG_BLOCK_ROWS;
    for (size_t s = start; s < end; s += run) {
        size_t e = end - s < run ? end : s + run;
        size_t m = e - s;
        size_t *colv = (size_t *)scratch;
        size_t *triv = colv + nlisted * m;
        double *valv = scratch + 2 * nlisted * m;
        double *wv = valv + nlisted * m;
        double *wblk = wv + nlisted * m;
        for (size_t t = 0, q = 0, c0 = 0; t < nterms; ++t) {
            const zag_term *a = &terms[t];
            if (a->stride == -2) {
                for (size_t ca = 0; ca < a->width; ++ca) {
                    const double *x = a->block + ca * a->nrows + s;
                    double *wx = wblk + (c0 + ca) * m;
                    for (size_t r = 0; r < m; ++r) wx[r] = w[s + r] * x[r];
                }
                c0 += a->width;
                continue;
            }
            if (!listed(a)) continue;
            size_t *c = colv + q * m, *tr = triv + q * m;
            double *v = valv + q * m, *wa = wv + q * m;
            for (size_t r = 0; r < m; ++r) {
                size_t col = column_index(a, s + r);
                c[r] = col;
                tr[r] = col == SIZE_MAX ? 0 : triangle_start(col);
                v[r] = term_value(a, s + r);
                wa[r] = w[s + r] * v[r];
            }
            ++q;
        }
        for (size_t j = 0, qj = 0; j < nterms; ++j) {
            const zag_term *b = &terms[j];
            if (b->stride == -2) {
                for (size_t cb = 0; cb < b->width; ++cb) {
                    size_t col = b->offset + cb;
                    size_t tsc = triangle_start(col);
                    const double *bcol = b->block + cb * b->nrows;
                    for (size_t r = s; r < e; ++r) {
                        double vb = bcol[r];
                        if (vb == 0) continue;
                        double wx = w[r] * vb;
                        block[packed + col] += wx * z[r];
                        block[tsc + col] += wx * vb;
                        for (size_t ca = 0; ca < cb; ++ca) {
                            double va = b->block[r + ca * b->nrows];
                            if (va != 0)
                                block[tsc + b->offset + ca] += wx * va;
                        }
                        for (size_t i = 0, qi = 0; i < j; ++i) {
                            const zag_term *a = &terms[i];
                            if (a->stride == -2) {
                                for (size_t ca = 0; ca < a->width; ++ca) {
                                    double va = a->block[r + ca * a->nrows];
                                    if (va != 0)
                                        block[tsc + a->offset + ca] += wx * va;
                                }
                            } else if (listed(a)) {
                                size_t row = colv[qi * m + (r - s)];
                                double *cell = row != SIZE_MAX ? block + (tsc + row)
                                                               : trash + ((r + qi) & mask);
                                *cell += wx * valv[qi * m + (r - s)];
                                ++qi;
                            }
                        }
                    }
                }
                continue;
            }
            if (!listed(b)) continue;
            const size_t *cbv = colv + qj * m, *tb = triv + qj * m;
            const double *vb = valv + qj * m, *wb = wv + qj * m;
            for (size_t r = 0; r < m; ++r) {
                size_t col = cbv[r];
                int on = col != SIZE_MAX;
                size_t t = tb[r];
                double vbr = vb[r];
                double *rhs = on ? block + (packed + col) : trash + (r & mask);
                double *diag = on ? block + (t + col) : trash + ((r + 8) & mask);
                *rhs += wb[r] * z[s + r];
                *diag += wb[r] * vbr;
                for (size_t qa = 0; qa < qj; ++qa) {
                    size_t row = colv[qa * m + r];
                    double *cell = on && row != SIZE_MAX ? block + (t + row)
                                                         : trash + ((r + qa) & mask);
                    *cell += wv[qa * m + r] * vbr;
                }
            }
            /* Earlier block terms, from their weighted columns. */
            for (size_t i = 0, ca0 = 0; i < j; ++i) {
                const zag_term *a = &terms[i];
                if (a->stride != -2) continue;
                for (size_t r = 0; r < m; ++r) {
                    int on = cbv[r] != SIZE_MAX;
                    double *cells = on ? block + (tb[r] + a->offset) : trash + ZAG_TRASH;
                    for (size_t ca = 0; ca < a->width; ++ca)
                        cells[ca] += wblk[(ca0 + ca) * m + r] * vb[r];
                }
                ca0 += a->width;
            }
            ++qj;
        }
    }
}

zag_status zag_add(zag_accumulator *state, const zag_term *terms, size_t nterms,
                   const double *w, const double *z, size_t rows)
{
    for (size_t r = 0; r < rows; ++r)
        if (!isfinite(w[r]) || w[r] < 0 || !isfinite(z[r])) return ZAG_DATA;
    for (size_t t = 0; t < nterms; ++t)
        if (!valid_term(&terms[t], rows)) return ZAG_DATA;

    size_t cells = state->packed + state->k;
    size_t span = cells + ZAG_GUARD; /* a buffer and its guard */
    double *total = state->workspace;
    double *bufs = total + span; /* state->nthreads block buffers */
    double *partial = bufs + (size_t)state->nthreads * span;
    size_t entries = scratch_entries(state->k);
    size_t per_thread = 4 * entries + state->k + ZAG_TRASH + ZAG_GUARD;
    double *scratch = partial + span; /* row scratch, then trash, per thread */

    /* Blocks follow the global row index across calls, so batch boundaries
     * never move a block. Complete blocks are summed one per thread and the
     * block sums are added to the total in block order: the result is
     * bit-identical at any thread count (D7). */
    size_t start = 0;
    if (state->used > 0) {
        /* Complete the partial block an earlier batch began. A batch that
         * starts on a block boundary has none and goes to the threads
         * whole (#39). */
        size_t room = ZAG_BLOCK_ROWS - state->used;
        if (rows < room) {
            add_rows(partial, state->packed, terms, nterms, w, z, 0, rows,
                     scratch, scratch + 4 * entries, entries);
            state->used += rows;
            state->rows_total += rows;
            return ZAG_OK;
        }
        add_rows(partial, state->packed, terms, nterms, w, z, 0, room,
                 scratch, scratch + 4 * entries, entries);
        for (size_t i = 0; i < cells; ++i) total[i] += partial[i];
        memset(partial, 0, cells * sizeof(double));
        state->used = 0;
        start = room;
    }
    size_t nfull = (rows - start) / ZAG_BLOCK_ROWS;
    unsigned nt = state->nthreads;
    for (size_t chunk = 0; chunk < nfull; chunk += nt) {
        size_t cb = nfull - chunk < nt ? nfull - chunk : nt;
        /* One block per thread, then each cell adds the block sums in block
         * order; splitting the cells across threads keeps that order. */
#ifdef _OPENMP
#pragma omp parallel num_threads((int)nt) if (nt > 1)
#endif
        {
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
            for (size_t t = 0; t < cb; ++t) {
                double *buf = bufs + t * span;
                memset(buf, 0, cells * sizeof(double));
                add_rows(buf, state->packed, terms, nterms, w, z,
                         start + t * ZAG_BLOCK_ROWS, start + (t + 1) * ZAG_BLOCK_ROWS,
                         scratch + t * per_thread, scratch + t * per_thread + 4 * entries,
                         entries);
            }
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
            for (size_t i = 0; i < cells; ++i)
                for (size_t t = 0; t < cb; ++t) total[i] += bufs[t * span + i];
        }
        start += cb * ZAG_BLOCK_ROWS;
    }
    if (start < rows) {
        add_rows(partial, state->packed, terms, nterms, w, z, start, rows,
                 scratch, scratch + 4 * entries, entries);
        state->used = rows - start;
    }
    state->rows_total += rows;
    return ZAG_OK;
}

static int valid_codes(const zag_term *term, size_t rows)
{
    if (term->stride < 0) return 1;
    for (size_t r = 0; r < rows; ++r) {
        if ((size_t)term->left[r] > (term->stride == 0 ? term->width
                                     : term->width / (size_t)term->stride))
            return 0;
        if (term->stride > 0 && (unsigned int)term->right[r] > (unsigned int)term->stride)
            return 0;
    }
    return 1;
}

/* Rows [start, end) of eta, term by term. Products are formed in a loop of
 * their own and added in the next, as R's vector arithmetic does: within
 * one loop GCC in its default GNU mode would fuse a product and a sum into
 * one multiply-add, rounding once instead of twice (#39). */
static void eta_rows(const zag_term *terms, size_t nterms, const double *beta,
                     const double *base, double *eta, size_t start, size_t end)
{
    double dot[ZAG_BLOCK_ROWS], prod[ZAG_BLOCK_ROWS];
    size_t m = end - start;
    for (size_t r = start; r < end; ++r) eta[r] = base[r];
    for (size_t t = 0; t < nterms; ++t) {
        const zag_term *term = &terms[t];
        if (term->stride == -1) {
            double b = beta[term->offset];
            const double *x = term->linear + start;
            for (size_t r = 0; r < m; ++r) prod[r] = b * x[r];
            for (size_t r = 0; r < m; ++r) eta[start + r] = eta[start + r] + prod[r];
        } else if (term->stride == -2) {
            for (size_t r = 0; r < m; ++r) dot[r] = 0;
            for (size_t c = 0; c < term->width; ++c) {
                double b = beta[term->offset + c];
                const double *col = term->block + c * term->nrows + start;
                for (size_t r = 0; r < m; ++r) prod[r] = col[r] * b;
                for (size_t r = 0; r < m; ++r) dot[r] = dot[r] + prod[r];
            }
            for (size_t r = 0; r < m; ++r) eta[start + r] = eta[start + r] + dot[r];
        } else if (term->stride == 0) {
            /* The base row adds nothing: indexing beta one column early
             * by the level code, with the base taken out, keeps the loop
             * free of a branch per row. */
            const double *b = beta + term->offset;
            for (size_t r = start; r < end; ++r) {
                int code = term->left[r];
                if (code > 0) eta[r] = eta[r] + b[code - 1];
            }
        } else {
            for (size_t r = start; r < end; ++r) {
                size_t col = column_index(term, r);
                if (col != SIZE_MAX) eta[r] = eta[r] + beta[col];
            }
        }
    }
}

zag_status zag_eta(const zag_term *terms, size_t nterms, const double *beta,
                   const double *base, double *eta, size_t rows)
{
    for (size_t t = 0; t < nterms; ++t)
        if (!valid_codes(&terms[t], rows)) return ZAG_DATA;
    size_t nblocks = (rows + ZAG_BLOCK_ROWS - 1) / ZAG_BLOCK_ROWS;
#ifdef _OPENMP
    unsigned nt = zag_nthreads;
#pragma omp parallel for num_threads((int)nt) schedule(static) if (nt > 1 && nblocks > 1)
#endif
    for (size_t i = 0; i < nblocks; ++i) {
        size_t start = i * ZAG_BLOCK_ROWS;
        size_t end = start + ZAG_BLOCK_ROWS < rows ? start + ZAG_BLOCK_ROWS : rows;
        eta_rows(terms, nterms, beta, base, eta, start, end);
    }
    return ZAG_OK;
}

void zag_finish(const zag_accumulator *state, double *dense, double *rhs)
{
    const double *total = state->workspace;
    const double *block = total + (state->packed + state->k + ZAG_GUARD) * (1 + state->nthreads);
    for (size_t j = 0; j < state->k; ++j) {
        size_t pos = triangle_start(j);
        for (size_t i = 0; i <= j; ++i) {
            double value = total[pos + i] + block[pos + i];
            dense[state->k * j + i] = dense[state->k * i + j] = value;
        }
        rhs[j] = total[state->packed + j] + block[state->packed + j];
    }
}
