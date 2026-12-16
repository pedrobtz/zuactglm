#include "zag_accumulate.h"
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

int zag_ctest_cd(void); /* test_cd.c */

#define CHECK(condition) do { if (!(condition)) { \
    fprintf(stderr, "check failed at line %d: %s\n", __LINE__, #condition); \
    return 1; } } while (0)

/* fail_at fails that call without allocating; failed records that malloc
 * itself returned NULL, as the alloc-failure sweep makes it do. */
struct counter { size_t calls, bytes, fail_at; double *allocation; int failed; };

static double *counted_alloc(size_t count, void *context)
{
    struct counter *c = context;
    c->calls++;
    c->bytes += count * sizeof(double);
    if (c->calls == c->fail_at) return NULL;
    c->allocation = malloc(count * sizeof(double));
    if (!c->allocation) c->failed = 1;
    return c->allocation;
}

/* zag_init through counted_alloc. Every allocation in this driver is one of
 * these, so each position the alloc-failure sweep fails lands here: the core
 * must then return ZAG_MEMORY with no workspace, and the run stops reporting
 * ZAG_MEMORY, the sweep's target (#44). */
#define INIT_OK(state, k, budget, counter) do { \
    zag_status init_ = zag_init(&(state), (k), (budget), counted_alloc, &(counter)); \
    if ((counter).failed) { \
        CHECK(init_ == ZAG_MEMORY && (state).workspace == NULL); \
        fputs("ZAG_MEMORY\n", stderr); \
        return 2; } \
    CHECK(init_ == ZAG_OK); } while (0)

/* zag_init's workspace in doubles, from the layout zag_accumulate.h and
 * design §4.5 give it: the running total, one block buffer per thread and
 * the partial block, each the packed triangle and the right-hand side, then
 * each thread's row scratch. Computed here from the header's parameters, so
 * a change to the layout fails this check rather than moving it (#44). */
static size_t scratch_cells(size_t k)
{
    return 4 * (k > ZAG_SCRATCH ? k : ZAG_SCRATCH) + k + ZAG_TRASH;
}

static size_t workspace_cells(size_t k, size_t threads)
{
    return (threads + 2) * (k * (k + 1) / 2 + k) + threads * scratch_cells(k);
}

/* The size zag_init asks for, without allocating it: the allocator records
 * the request and fails it. */
static int requested(size_t k, unsigned threads, size_t budget, size_t *bytes,
                     unsigned *used)
{
    struct counter counter = {0};
    counter.fail_at = 1;
    zag_accumulator state;
    zag_set_threads(threads);
    CHECK(zag_init(&state, k, budget, counted_alloc, &counter) == ZAG_MEMORY);
    CHECK(counter.calls == 1 && state.workspace == NULL);
    *bytes = counter.bytes;
    *used = zag_get_threads();
    zag_set_threads(1);
    return 0;
}

static int workspace(void)
{
    size_t bytes;
    unsigned used;
    /* Design §4.5: 66 kB of row scratch per thread at the case study's 124
     * coefficients, 32 * 2048 + 8 * (124 + 16) bytes. */
    CHECK(scratch_cells(124) * sizeof(double) == 66656u);
    /* Either side of ZAG_SCRATCH columns, at one to three threads. */
    const size_t ks[] = {1, 2, 124, 1000, ZAG_SCRATCH - 1, ZAG_SCRATCH, ZAG_SCRATCH + 1};
    for (size_t i = 0; i < sizeof ks / sizeof ks[0]; ++i) {
        for (unsigned t = 1; t <= 3; ++t) {
            CHECK(requested(ks[i], t, SIZE_MAX, &bytes, &used) == 0);
            CHECK(used == t && bytes == workspace_cells(ks[i], t) * sizeof(double));
        }
    }
    /* The memory budget caps the threads (D13): a budget of exactly t
     * threads' workspace keeps t, one byte less gives t - 1, one more keeps
     * t. One thread always runs once the dense Hessian fits, even when its
     * row scratch takes the workspace past the budget (§4.5). */
    for (unsigned t = 2; t <= 4; ++t) {
        size_t need = workspace_cells(2, t) * sizeof(double);
        CHECK(requested(2, t, need, &bytes, &used) == 0 && used == t && bytes == need);
        CHECK(requested(2, t, need - 1, &bytes, &used) == 0 && used == t - 1 &&
              bytes == workspace_cells(2, t - 1) * sizeof(double));
        CHECK(requested(2, t, need + 1, &bytes, &used) == 0 && used == t && bytes == need);
    }
    CHECK(requested(2, 4, 80, &bytes, &used) == 0 && used == 1 &&
          bytes == workspace_cells(2, 1) * sizeof(double) && bytes > 80);
    /* The thread count is clamped to 1..ZAG_MAX_THREADS. */
    const unsigned asked[] = {0, 1, 2, ZAG_MAX_THREADS - 1, ZAG_MAX_THREADS,
                              ZAG_MAX_THREADS + 1, (unsigned)-1};
    const unsigned got[] = {1, 1, 2, ZAG_MAX_THREADS - 1, ZAG_MAX_THREADS,
                            ZAG_MAX_THREADS, ZAG_MAX_THREADS};
    for (size_t i = 0; i < sizeof asked / sizeof asked[0]; ++i) {
        zag_set_threads(asked[i]);
        CHECK(zag_get_threads() == got[i]);
    }
    zag_set_threads(1);
    return 0;
}

static int equations(void)
{
    /* X = [(2,0,1,0,0), (-1,1,0,0,0), (3,1,1,1,0), (4,0,1,0,1)] */
    double x[] = {2, -1, 3, 4}, w[] = {1, 2, 3, 4}, z[] = {-2, 2, 1, 3};
    int a[] = {0, 1, 1, 0}, b[] = {1, 0, 1, 1}, c[] = {0, 0, 1, 2};
    zag_term terms[] = {{0,1,-1,x,NULL,NULL}, {1,1,0,NULL,a,NULL},
                        {2,1,0,NULL,b,NULL}, {3,2,2,NULL,b,c}};
    const double design[][5] = {{2,0,1,0,0}, {-1,1,0,0,0},
                                {3,1,1,1,0}, {4,0,1,0,1}};
    struct counter counter = {0};
    zag_accumulator state;
    INIT_OK(state, 5, SIZE_MAX, counter);
    CHECK(zag_add(&state, terms, 4, w, z, 4) == ZAG_OK);
    double h[25], rhs[5], grad[] = {4,1,3,2,7};
    double original[5];
    memcpy(original, grad, sizeof grad);
    zag_finish(&state, h, rhs);
    zag_hessian store = {5, h};
    zag_update_gradient(&store, 3, 2.5, grad);
    for (size_t j = 0; j < 5; ++j) {
        double target = 0;
        for (size_t i = 0; i < 4; ++i) target += design[i][j] * w[i] * z[i];
        CHECK(rhs[j] == target);
        for (size_t k = 0; k < 5; ++k) {
            target = 0;
            for (size_t i = 0; i < 4; ++i)
                target += design[i][k] * w[i] * design[i][j];
            CHECK(zag_column(&store, j)[k] == target);
            if (k == j) CHECK(zag_diagonal(&store, k) == target);
            if (k == 3) CHECK(grad[j] == original[j] - 2.5 * target);
        }
    }
    free(counter.allocation);
    return 0;
}

/* Linear, block (spline-like), factor, block and linear terms, so that each
 * pair of term kinds meets in add_rows, with zeros in the blocks and rows at
 * the factor's base. Small integers keep every product and sum exact. */
enum { brows = 6, bk = 7 };
static const double ones[brows] = {1, 1, 1, 1, 1, 1};
static const double bdata[2 * brows] = {1, 0, 3, 0, 2, 1, 0, 2, 1, 0, -1, 1};
static const double cdata[brows] = {0, 1, -1, 2, 0, 1};
static const double vdata[brows] = {2, -1, 0, 1, 3, -2};
static const int fdata[brows] = {0, 1, 2, 1, 0, 2};
static const double bw[brows] = {1, 2, 1, 3, 1, 2}, bz[brows] = {1, -1, 2, 0, 3, 1};

static void block_terms(zag_term *t, const double *b, const double *c, const double *v,
                        const int *f, size_t start)
{
    t[0] = (zag_term){.offset = 0, .width = 1, .stride = -1, .linear = ones + start};
    t[1] = (zag_term){.offset = 1, .width = 2, .stride = -2, .block = b + start, .nrows = brows};
    t[2] = (zag_term){.offset = 3, .width = 2, .stride = 0, .left = f + start};
    t[3] = (zag_term){.offset = 5, .width = 1, .stride = -2, .block = c + start, .nrows = brows};
    t[4] = (zag_term){.offset = 6, .width = 1, .stride = -1, .linear = v + start};
}

static void block_design(double design[brows][bk])
{
    for (size_t i = 0; i < brows; ++i) {
        const double row[bk] = {1, bdata[i], bdata[brows + i], fdata[i] == 1, fdata[i] == 2,
                                cdata[i], vdata[i]};
        memcpy(design[i], row, sizeof row);
    }
}

static int block_equations(void)
{
    double design[brows][bk];
    block_design(design);
    double h[2][bk * bk], rhs[2][bk];
    /* Whole, then cut 2 + 4 rows through the partial block. */
    for (int cut = 0; cut < 2; ++cut) {
        struct counter counter = {0};
        zag_accumulator state;
        zag_term terms[5];
        INIT_OK(state, bk, SIZE_MAX, counter);
        if (cut) {
            block_terms(terms, bdata, cdata, vdata, fdata, 0);
            CHECK(zag_add(&state, terms, 5, bw, bz, 2) == ZAG_OK);
            block_terms(terms, bdata, cdata, vdata, fdata, 2);
            CHECK(zag_add(&state, terms, 5, bw + 2, bz + 2, brows - 2) == ZAG_OK);
        } else {
            block_terms(terms, bdata, cdata, vdata, fdata, 0);
            CHECK(zag_add(&state, terms, 5, bw, bz, brows) == ZAG_OK);
        }
        CHECK(state.rows_total == brows);
        zag_finish(&state, h[cut], rhs[cut]);
        free(counter.allocation);
    }
    CHECK(memcmp(h[0], h[1], sizeof h[0]) == 0 && memcmp(rhs[0], rhs[1], sizeof rhs[0]) == 0);
    for (size_t j = 0; j < bk; ++j) {
        double target = 0;
        for (size_t i = 0; i < brows; ++i) target += design[i][j] * bw[i] * bz[i];
        CHECK(rhs[0][j] == target);
        for (size_t l = 0; l < bk; ++l) {
            target = 0;
            for (size_t i = 0; i < brows; ++i) target += design[i][l] * bw[i] * design[i][j];
            CHECK(h[0][bk * j + l] == target);
        }
    }
    return 0;
}

/* The same equations at any thread count and batch cut (D7): blocks follow
 * the global row index and their sums are added in block order. */
static int threads_and_batches(void)
{
    enum { n = 3 * ZAG_BLOCK_ROWS + 300 };
    static double x[n], w[n], z[n];
    static int f[n];
    for (size_t i = 0; i < n; ++i) {
        x[i] = sin((double)i / 7);
        f[i] = (int)((i + i / 5) % 3);
        w[i] = (double)(i % 11) / 7;
        z[i] = cos((double)i / 9) + x[i] / 3;
    }
    const size_t cuts[][4] = {{0, n, n, n}, {0, 1000, 2048, n}, {0, 1023, 1024, n},
                              {0, 1, 3 * ZAG_BLOCK_ROWS, n}};
    const unsigned threads[] = {1, 2, 3, 5};
    double h0[9], r0[3];
    for (size_t c = 0; c < sizeof cuts / sizeof cuts[0]; ++c) {
        for (size_t t = 0; t < sizeof threads / sizeof threads[0]; ++t) {
            struct counter counter = {0};
            zag_accumulator state;
            zag_set_threads(threads[t]);
            INIT_OK(state, 3, SIZE_MAX, counter);
            CHECK(state.nthreads == threads[t]);
            for (size_t b = 0; b < 3; ++b) {
                size_t from = cuts[c][b], to = cuts[c][b + 1];
                zag_term terms[] = {
                    {.offset = 0, .width = 1, .stride = -1, .linear = x + from},
                    {.offset = 1, .width = 2, .stride = 0, .left = f + from}};
                CHECK(zag_add(&state, terms, 2, w + from, z + from, to - from) == ZAG_OK);
            }
            CHECK(state.rows_total == n && state.used == n % ZAG_BLOCK_ROWS);
            double h[9], r[3];
            zag_finish(&state, h, r);
            free(counter.allocation);
            if (c == 0 && t == 0) {
                memcpy(h0, h, sizeof h);
                memcpy(r0, r, sizeof r);
            }
            CHECK(memcmp(h, h0, sizeof h) == 0 && memcmp(r, r0, sizeof r) == 0);
        }
    }
    zag_set_threads(1);
    /* Against the sums written out, to rounding: the order differs. */
    double xx = 0, xf = 0, xz = 0;
    for (size_t i = 0; i < n; ++i) {
        xx += w[i] * x[i] * x[i];
        if (f[i] == 2) xf += w[i] * x[i];
        xz += w[i] * x[i] * z[i];
    }
    CHECK(fabs(h0[0] - xx) <= 1e-12 * xx && fabs(r0[0] - xz) <= 1e-12 * fabs(xz));
    CHECK(fabs(h0[2] - xf) <= 1e-12 * fabs(xf) && h0[2] == h0[6]);
    return 0;
}

/* zag_eta against base + X beta written out; the values are exact. */
static int eta(void)
{
    double design[brows][bk];
    block_design(design);
    const double beta[bk] = {0.5, 1, -2, 3, -1, 0.25, 2};
    const double base[brows] = {0.5, -1, 0, 2, 1, -0.5};
    double out[brows];
    zag_term terms[5];
    block_terms(terms, bdata, cdata, vdata, fdata, 0);
    CHECK(zag_eta(terms, 5, beta, base, out, brows) == ZAG_OK);
    for (size_t i = 0; i < brows; ++i) {
        double target = base[i];
        for (size_t j = 0; j < bk; ++j) target += design[i][j] * beta[j];
        CHECK(out[i] == target);
    }
    /* The interaction of equations(): cells (b, c) = (1, 1) and (1, 2). */
    double x[] = {2, -1, 3, 4};
    int a[] = {0, 1, 1, 0}, b[] = {1, 0, 1, 1}, c[] = {0, 0, 1, 2};
    zag_term inter[] = {{.offset = 0, .width = 1, .stride = -1, .linear = x},
                        {.offset = 1, .width = 1, .stride = 0, .left = a},
                        {.offset = 2, .width = 1, .stride = 0, .left = b},
                        {.offset = 3, .width = 2, .stride = 2, .left = b, .right = c}};
    const double design2[][5] = {{2,0,1,0,0}, {-1,1,0,0,0}, {3,1,1,1,0}, {4,0,1,0,1}};
    const double beta2[] = {0.5, -1, 2, 0.25, -4}, zero[4] = {0};
    double out2[4];
    CHECK(zag_eta(inter, 4, beta2, zero, out2, 4) == ZAG_OK);
    for (size_t i = 0; i < 4; ++i) {
        double target = 0;
        for (size_t j = 0; j < 5; ++j) target += design2[i][j] * beta2[j];
        CHECK(out2[i] == target);
    }
    /* Rows across several blocks, each computed on its own. */
    enum { n = 2 * ZAG_BLOCK_ROWS + 5 };
    static double xs[n], bases[n], etas[n];
    for (size_t i = 0; i < n; ++i) { xs[i] = (double)(i % 13) - 6; bases[i] = (double)(i % 3); }
    zag_term one = {.offset = 0, .width = 1, .stride = -1, .linear = xs};
    const double half = 0.5;
    CHECK(zag_eta(&one, 1, &half, bases, etas, n) == ZAG_OK);
    for (size_t i = 0; i < n; ++i) CHECK(etas[i] == bases[i] + 0.5 * xs[i]);
    return 0;
}

/* Each code outside its term, each non-finite or negative weight and each
 * non-finite value is refused with ZAG_DATA, leaving the equations of the
 * batches before it, or eta, untouched. A code equal to the term's width is
 * the last level and is accepted. */
static int refusals(void)
{
    struct counter counter = {0};
    zag_accumulator state;
    zag_term terms[5];
    INIT_OK(state, bk, SIZE_MAX, counter);
    block_terms(terms, bdata, cdata, vdata, fdata, 0);
    CHECK(zag_add(&state, terms, 5, bw, bz, brows) == ZAG_OK);
    double h0[bk * bk], r0[bk], h[bk * bk], r[bk];
    zag_finish(&state, h0, r0);
    for (int bad = 0; bad < 10; ++bad) {
        double b[2 * brows], c[brows], v[brows], w[brows], z[brows];
        int f[brows];
        memcpy(b, bdata, sizeof b); memcpy(c, cdata, sizeof c); memcpy(v, vdata, sizeof v);
        memcpy(w, bw, sizeof w); memcpy(z, bz, sizeof z); memcpy(f, fdata, sizeof f);
        switch (bad) {
        case 0: w[2] = -1; break;
        case 1: w[2] = NAN; break;
        case 2: w[5] = INFINITY; break;
        case 3: z[3] = INFINITY; break;
        case 4: z[0] = NAN; break;
        case 5: v[1] = NAN; break;
        case 6: b[brows + 4] = INFINITY; break;
        case 7: c[5] = -INFINITY; break;
        case 8: f[1] = 3; break;
        case 9: f[4] = -1; break;
        }
        block_terms(terms, b, c, v, f, 0);
        CHECK(zag_add(&state, terms, 5, w, z, brows) == ZAG_DATA);
        zag_finish(&state, h, r);
        CHECK(memcmp(h, h0, sizeof h) == 0 && memcmp(r, r0, sizeof r) == 0);
        if (bad >= 8) {
            const double beta[bk] = {0};
            double out[brows] = {42, 42, 42, 42, 42, 42};
            CHECK(zag_eta(terms, 5, beta, bz, out, brows) == ZAG_DATA);
            for (size_t i = 0; i < brows; ++i) CHECK(out[i] == 42);
        }
    }
    CHECK(state.rows_total == brows);
    free(counter.allocation);

    /* Interaction codes: left up to width / stride, right up to stride. */
    int left[] = {1, 0}, right[] = {2, 1};
    const double w2[] = {1, 1}, z2[] = {1, 1}, beta[2] = {1, 2};
    zag_term inter = {.offset = 0, .width = 2, .stride = 2, .left = left, .right = right};
    struct counter counter2 = {0};
    INIT_OK(state, 2, SIZE_MAX, counter2);
    CHECK(zag_add(&state, &inter, 1, w2, z2, 2) == ZAG_OK);
    double out[2];
    CHECK(zag_eta(&inter, 1, beta, z2, out, 2) == ZAG_OK && out[0] == 3 && out[1] == 1);
    const int lefts[][2] = {{2, 0}, {1, -1}, {1, 0}, {1, 0}};
    const int rights[][2] = {{1, 1}, {1, 1}, {3, 1}, {1, -1}};
    for (size_t i = 0; i < 4; ++i) {
        memcpy(left, lefts[i], sizeof left);
        memcpy(right, rights[i], sizeof right);
        CHECK(zag_add(&state, &inter, 1, w2, z2, 2) == ZAG_DATA);
        out[0] = out[1] = 42;
        CHECK(zag_eta(&inter, 1, beta, z2, out, 2) == ZAG_DATA && out[0] == 42 && out[1] == 42);
    }
    CHECK(state.rows_total == 2);
    free(counter2.allocation);
    return 0;
}

static int factor_memory(size_t rows, size_t *calls, size_t *bytes)
{
    enum { levels = 1000 };
    struct counter counter = {0};
    zag_accumulator state;
    INIT_OK(state, levels, SIZE_MAX, counter);
    const double one = 1, two = 2;
    int level = levels;
    zag_term term = {0, levels, 0, NULL, &level, NULL};
    for (size_t i = 0; i < rows; ++i)
        CHECK(zag_add(&state, &term, 1, &one, &two, 1) == ZAG_OK);
    static double h[levels * levels], rhs[levels];
    zag_finish(&state, h, rhs);
    CHECK(h[levels * levels - 1] == (double) rows);
    CHECK(rhs[levels - 1] == 2 * (double) rows);
    CHECK(h[0] == 0 && rhs[0] == 0);
    *calls = counter.calls;
    *bytes = counter.bytes;
    free(counter.allocation);
    return 0;
}

static int allocation_case(size_t fail)
{
    struct counter counter = {0};
    counter.fail_at = fail;
    zag_accumulator state;
    zag_status status = zag_init(&state, 2, 80, counted_alloc, &counter);
    CHECK(counter.calls == 1);
    if (fail) {
        CHECK(status == ZAG_MEMORY);
        CHECK(state.workspace == NULL && counter.allocation == NULL);
    } else {
        if (counter.failed) {
            CHECK(status == ZAG_MEMORY && state.workspace == NULL);
            fputs("ZAG_MEMORY\n", stderr);
            return 2;
        }
        CHECK(status == ZAG_OK && state.workspace == counter.allocation);
        double h[4], rhs[2];
        zag_finish(&state, h, rhs);
        CHECK(h[3] == 0 && rhs[1] == 0);
        free(counter.allocation);
    }
    return 0;
}

static int limits(void)
{
    size_t bytes = 0;
    CHECK(zag_hessian_bytes(1, &bytes) == ZAG_OK && bytes == 24);
    CHECK(zag_hessian_bytes(2, &bytes) == ZAG_OK && bytes == 80);
    CHECK(zag_hessian_bytes(4000, &bytes) == ZAG_OK && bytes == 256032000);
    CHECK(zag_hessian_bytes(0, &bytes) == ZAG_SIZE && bytes == 0);
    CHECK(zag_hessian_bytes(SIZE_MAX, &bytes) == ZAG_SIZE && bytes == 0);
    /* Largest k whose (2*k+1)*k doubles fit a size_t on each target. */
    size_t edge = sizeof(size_t) == 8 ? 1073741823u : 16383u;
    CHECK(zag_hessian_bytes(edge - 1, &bytes) == ZAG_OK);
    CHECK(zag_hessian_bytes(edge, &bytes) == ZAG_OK);
    CHECK(zag_hessian_bytes(edge + 1, &bytes) == ZAG_SIZE && bytes == 0);
    zag_accumulator state;
    struct counter counter = {0};
    CHECK(zag_init(&state, 2, 79, counted_alloc, &counter) == ZAG_SIZE);
    CHECK(zag_init(&state, SIZE_MAX, SIZE_MAX, counted_alloc, &counter) == ZAG_SIZE);
    CHECK(counter.calls == 0 && state.workspace == NULL);
    INIT_OK(state, 2, 81, counter);
    free(counter.allocation);
    return 0;
}

int main(int argc, char **argv)
{
    if (argc == 2 && strcmp(argv[1], "--baseline") == 0) return 0;
    size_t small_calls, large_calls, small_bytes, large_bytes;
    CHECK(workspace() == 0);
    CHECK(equations() == 0);
    CHECK(factor_memory(1, &small_calls, &small_bytes) == 0);
    CHECK(factor_memory(1025, &large_calls, &large_bytes) == 0);
    CHECK(small_calls == 1 && large_calls == small_calls);
    CHECK(small_bytes == workspace_cells(1000, 1) * sizeof(double));
    CHECK(large_bytes == small_bytes);
    CHECK(block_equations() == 0);
    CHECK(threads_and_batches() == 0);
    CHECK(eta() == 0);
    CHECK(refusals() == 0);
    CHECK(zag_ctest_cd() == 0);
    CHECK(limits() == 0);
    CHECK(allocation_case(1) == 0);
    CHECK(allocation_case(0) == 0);
    return 0;
}
