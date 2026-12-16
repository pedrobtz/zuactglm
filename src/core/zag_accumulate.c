#include "zag_accumulate.h"
#include <math.h>
#include <stdint.h>
#include <string.h>

#ifdef _OPENMP
#include <omp.h>
#endif

static unsigned zag_nthreads = 1;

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

zag_status zag_init(zag_accumulator *state, size_t k, size_t budget,
                    zag_alloc allocate, void *owner)
{
    size_t bytes;
    *state = (zag_accumulator){0};
    if (zag_hessian_bytes(k, &bytes) != ZAG_OK || bytes > budget)
        return ZAG_SIZE;
    size_t packed = k * (k + 1) / 2;
    size_t cells0 = packed + k; /* one block buffer: total + packed triangle + rhs */
    /* Workspace: the running total, one block buffer per thread, and one
     * partial block. The thread count is capped by the memory budget (D13). */
    unsigned nt = zag_nthreads;
    while (nt > 1 && cells0 * ((size_t)nt + 2) > budget / sizeof(double)) nt--;
    zag_nthreads = nt;
    size_t cells = cells0 * ((size_t)nt + 2);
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

/* The inner loop streams rows for a fixed term or term pair. No row-sized
 * scratch is needed, including for sparse factor-by-factor crosses. Block
 * terms (-2) contribute all their columns per row. */
static void add_rows(double *block, size_t packed, const zag_term *terms,
                     size_t nterms, const double *w, const double *z,
                     size_t start, size_t end)
{
    for (size_t j = 0; j < nterms; ++j) {
        const zag_term *b = &terms[j];
        if (b->stride == -2) {
            for (size_t cb = 0; cb < b->width; ++cb) {
                size_t col = b->offset + cb;
                for (size_t r = start; r < end; ++r) {
                    double vb = b->block[r + cb * b->nrows];
                    if (vb == 0) continue;
                    double wx = w[r] * vb;
                    block[packed + col] += wx * z[r];
                    block[triangle_start(col) + col] += wx * vb;
                    for (size_t ca = 0; ca < cb; ++ca) {
                        double va = b->block[r + ca * b->nrows];
                        if (va != 0)
                            block[triangle_start(col) + b->offset + ca] += wx * va;
                    }
                    for (size_t i = 0; i < j; ++i) {
                        const zag_term *a = &terms[i];
                        if (a->stride == -2) {
                            for (size_t ca = 0; ca < a->width; ++ca) {
                                double va = a->block[r + ca * a->nrows];
                                if (va != 0)
                                    block[triangle_start(col) + a->offset + ca] += wx * va;
                            }
                        } else {
                            size_t row = column_index(a, r);
                            if (row != SIZE_MAX)
                                block[triangle_start(col) + row] += wx * term_value(a, r);
                        }
                    }
                }
            }
            continue;
        }
        for (size_t r = start; r < end; ++r) {
            size_t col = column_index(b, r);
            if (col == SIZE_MAX) continue;
            double value = term_value(b, r);
            double wx = w[r] * value;
            block[packed + col] += wx * z[r];
            block[triangle_start(col) + col] += wx * value;
        }
        for (size_t i = 0; i < j; ++i) {
            const zag_term *a = &terms[i];
            for (size_t r = start; r < end; ++r) {
                size_t col = column_index(b, r);
                if (col == SIZE_MAX) continue;
                if (a->stride == -2) {
                    for (size_t ca = 0; ca < a->width; ++ca) {
                        double va = a->block[r + ca * a->nrows];
                        if (va != 0)
                            block[triangle_start(col) + a->offset + ca] += (w[r] * va) * term_value(b, r);
                    }
                } else {
                    size_t row = column_index(a, r);
                    if (row == SIZE_MAX) continue;
                    block[triangle_start(col) + row] += (w[r] * term_value(a, r)) * term_value(b, r);
                }
            }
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
    double *total = state->workspace;
    double *bufs = total + cells; /* state->nthreads block buffers */
    double *partial = bufs + (size_t)state->nthreads * cells;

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
            add_rows(partial, state->packed, terms, nterms, w, z, 0, rows);
            state->used += rows;
            state->rows_total += rows;
            return ZAG_OK;
        }
        add_rows(partial, state->packed, terms, nterms, w, z, 0, room);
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
#pragma omp parallel num_threads((int)nt)
#endif
        {
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
            for (size_t t = 0; t < cb; ++t) {
                double *buf = bufs + t * cells;
                memset(buf, 0, cells * sizeof(double));
                add_rows(buf, state->packed, terms, nterms, w, z,
                         start + t * ZAG_BLOCK_ROWS, start + (t + 1) * ZAG_BLOCK_ROWS);
            }
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
            for (size_t i = 0; i < cells; ++i)
                for (size_t t = 0; t < cb; ++t) total[i] += bufs[t * cells + i];
        }
        start += cb * ZAG_BLOCK_ROWS;
    }
    if (start < rows) {
        add_rows(partial, state->packed, terms, nterms, w, z, start, rows);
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

/* Rows [start, end) of eta, term by term. Products are rounded before they
 * are added (one statement each), as R's vector arithmetic rounds them. */
static void eta_rows(const zag_term *terms, size_t nterms, const double *beta,
                     const double *base, double *eta, size_t start, size_t end)
{
    double dot[ZAG_BLOCK_ROWS];
    for (size_t r = start; r < end; ++r) eta[r] = base[r];
    for (size_t t = 0; t < nterms; ++t) {
        const zag_term *term = &terms[t];
        if (term->stride == -1) {
            double b = beta[term->offset];
            for (size_t r = start; r < end; ++r) {
                double p = b * term->linear[r];
                eta[r] = eta[r] + p;
            }
        } else if (term->stride == -2) {
            for (size_t r = start; r < end; ++r) dot[r - start] = 0;
            for (size_t c = 0; c < term->width; ++c) {
                double b = beta[term->offset + c];
                const double *col = term->block + c * term->nrows;
                for (size_t r = start; r < end; ++r) {
                    double p = col[r] * b;
                    dot[r - start] = dot[r - start] + p;
                }
            }
            for (size_t r = start; r < end; ++r) eta[r] = eta[r] + dot[r - start];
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
    size_t cells = state->packed + state->k;
    const double *total = state->workspace;
    const double *block = total + cells * (1 + state->nthreads);
    for (size_t j = 0; j < state->k; ++j) {
        size_t pos = triangle_start(j);
        for (size_t i = 0; i <= j; ++i) {
            double value = total[pos + i] + block[pos + i];
            dense[state->k * j + i] = dense[state->k * i + j] = value;
        }
        rhs[j] = total[state->packed + j] + block[state->packed + j];
    }
}

const double *zag_column(const zag_hessian *h, size_t j)
{
    return h->values + h->k * j;
}

double zag_diagonal(const zag_hessian *h, size_t j)
{
    return zag_column(h, j)[j];
}

void zag_update_gradient(const zag_hessian *h, size_t j, double step, double *g)
{
    const double *col = zag_column(h, j);
    for (size_t i = 0; i < h->k; ++i) g[i] -= step * col[i];
}
