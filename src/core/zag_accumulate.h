#ifndef ZAG_ACCUMULATE_H
#define ZAG_ACCUMULATE_H

#include <stddef.h>

#define ZAG_BLOCK_ROWS 1024u
#define ZAG_MAX_THREADS 64u

/* Each thread's row scratch holds 4 * max(ZAG_SCRATCH, k) cells, followed
 * by k + ZAG_TRASH trash cells that absorb the rows at a base level (#39).
 * ZAG_TRASH is a power of two. zag_init's workspace is, in doubles,
 * (nthreads + 2) * (k * (k + 1) / 2 + k) for the running total, one block
 * buffer per thread and the partial block, plus nthreads row scratches
 * (design §4.5; ctest/test_accumulate.c checks the size). */
#define ZAG_TRASH 16u

/* Cells between the workspace's regions (the total, each block buffer, the
 * partial block and each thread's row scratch), and after the last: 0 in
 * the package. The C test driver builds with some, fills them with a
 * canary and checks them after every call, so a loop that runs one cell
 * past its region, or a region placed off its offset, is seen (#119). */
#ifndef ZAG_GUARD
#define ZAG_GUARD 0u
#endif
#define ZAG_SCRATCH 2048u

typedef enum { ZAG_OK, ZAG_SIZE, ZAG_MEMORY, ZAG_DATA } zag_status;

/* Thread count for the block-parallel accumulation. Without OpenMP this is
 * always 1 and the results are identical. The block sums are combined in
 * global block order, never by a reduction, so the thread count changes speed,
 * never results (D7). */
void zag_set_threads(unsigned n);
unsigned zag_get_threads(void);
int zag_openmp_available(void);
unsigned zag_omp_max_threads(void);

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
    size_t k, packed, used, rows_total;
    unsigned nthreads;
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

/* The linear predictor of rows 0..rows-1 under coefficients beta:
 * eta[r] = base[r] plus each term's contribution, added in term order:
 * beta[offset] * x[r] for a linear term, the coefficient of the row's
 * level or cell (none at the base) for a factor or interaction, and for a
 * block term the products of the row's values with its coefficients,
 * summed in column order from zero. Each row is computed on its own, so
 * splitting rows across threads leaves every value unchanged (D7). Returns
 * ZAG_DATA, writing nothing, when a level code lies outside its term. */
zag_status zag_eta(const zag_term *terms, size_t nterms, const double *beta,
                   const double *base, double *eta, size_t rows);

typedef struct {
    size_t k;
    const double *values;  /* borrowed column-major dense matrix */
} zag_hessian;

const double *zag_column(const zag_hessian *h, size_t j);
double zag_diagonal(const zag_hessian *h, size_t j);
void zag_update_gradient(const zag_hessian *h, size_t j, double step, double *g);

#endif
