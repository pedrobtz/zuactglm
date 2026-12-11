#ifndef ZAG_ACCUMULATE_H
#define ZAG_ACCUMULATE_H

#include <stddef.h>

#define ZAG_BLOCK_ROWS 1024u

typedef enum { ZAG_OK, ZAG_SIZE, ZAG_MEMORY, ZAG_DATA } zag_status;

/* Each term covers disjoint consecutive columns starting at offset.
 * stride -1: one numeric column; 0: one factor; positive: the number of
 * non-reference right levels of an interaction; -2: a dense row-major
 * block of `width` columns (block[r * width + c]). Integer code 0 is the
 * base. Pointers are borrowed from the current batch only. */
typedef struct {
    size_t offset, width;
    int stride;
    const double *linear;
    const int *left, *right;
    const double *block; /* column-major rows x width when stride == -2 */
    size_t nrows;
} zag_term;

typedef double *(*zag_alloc)(size_t count, void *owner);
typedef struct {
    size_t k, packed, used;
    double *workspace;
} zag_accumulator;

/* The owner supplies one double-aligned allocation and releases it when done.
 * The R caller uses call-scoped R_alloc, the standalone driver uses malloc. */
zag_status zag_hessian_bytes(size_t k, size_t *bytes);
zag_status zag_init(zag_accumulator *state, size_t k, size_t budget,
                    zag_alloc allocate, void *owner);

/* Term offsets, widths and strides describe the same validated layout on
 * every call. On data error the previous complete batches are untouched. */
zag_status zag_add(zag_accumulator *state, const zag_term *terms, size_t nterms,
                   const double *w, const double *z, size_t rows);
void zag_finish(const zag_accumulator *state, double *dense, double *rhs);

typedef struct {
    size_t k;
    const double *values;  /* borrowed column-major dense matrix */
} zag_hessian;

const double *zag_column(const zag_hessian *h, size_t j);
double zag_diagonal(const zag_hessian *h, size_t j);
void zag_update_gradient(const zag_hessian *h, size_t j, double step, double *g);

#endif
