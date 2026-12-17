#ifndef ZAG_HESSIAN_H
#define ZAG_HESSIAN_H

#include <stddef.h>

/* The inner solver's view of the K x K Hessian (design §4.5, D13): it reads
 * the matrix through these accessors only, a column, a diagonal entry and
 * the update of a gradient by a step along a column, so another store (the
 * §14 random-effects release) replaces this struct and these three
 * functions without touching the solver. The store here is the dense
 * column-major matrix the accumulation and the split-coding map give. */
typedef struct {
    size_t k;
    const double *values;  /* borrowed column-major dense matrix */
} zag_hessian;

/* Column j, k values. */
static inline const double *zag_column(const zag_hessian *h, size_t j)
{
    return h->values + h->k * j;
}

/* H_jj. */
static inline double zag_diagonal(const zag_hessian *h, size_t j)
{
    return zag_column(h, j)[j];
}

/* g -= step * column j, element by element in index order. */
static inline void zag_update_gradient(const zag_hessian *h, size_t j, double step, double *g)
{
    const double *col = zag_column(h, j);
    for (size_t i = 0; i < h->k; ++i) g[i] -= step * col[i];
}

#endif
