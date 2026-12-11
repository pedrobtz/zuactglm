#include "zag_accumulate.h"
#include <math.h>
#include <stdint.h>
#include <string.h>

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
    size_t cells = 2 * (packed + k);
    double *workspace = allocate(cells, owner);
    if (!workspace) return ZAG_MEMORY;
    memset(workspace, 0, cells * sizeof(double));
    *state = (zag_accumulator){k, packed, 0, workspace};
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
    double *total = state->workspace, *block = total + cells;
    for (size_t start = 0; start < rows;) {
        size_t room = ZAG_BLOCK_ROWS - state->used;
        size_t count = rows - start < room ? rows - start : room;
        add_rows(block, state->packed, terms, nterms, w, z, start, start + count);
        state->used += count;
        start += count;
        if (state->used == ZAG_BLOCK_ROWS) {
            for (size_t i = 0; i < cells; ++i) total[i] += block[i];
            memset(block, 0, cells * sizeof(double));
            state->used = 0;
        }
    }
    return ZAG_OK;
}

void zag_finish(const zag_accumulator *state, double *dense, double *rhs)
{
    const double *total = state->workspace;
    const double *block = total + state->packed + state->k;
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
