#include "zag_accumulate.h"
#include "zag_hessian.h"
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
struct counter { size_t calls, bytes, fail_at, count; double *allocation; int failed;
                 const zag_accumulator *state; };

/* The workspace arrives filled with a NaN, so a cell the core reads before
 * zeroing or writing it shows in the result, and GUARD more cells of it
 * follow the request, which release() checks were never written. */
enum { GUARD = 4 };
static const uint64_t POISON = 0x7ff8dead0000beefu;

static double *counted_alloc(size_t count, void *context)
{
    struct counter *c = context;
    c->calls++;
    c->bytes += count * sizeof(double);
    if (c->calls == c->fail_at) return NULL;
    c->allocation = malloc((count + GUARD) * sizeof(double));
    if (!c->allocation) {
        c->failed = 1;
        return NULL;
    }
    for (size_t i = 0; i < count + GUARD; ++i)
        memcpy(c->allocation + i, &POISON, sizeof POISON);
    c->count = count;
    return c->allocation;
}

/* The canary in the ZAG_GUARD cells after each workspace region, which a
 * build with ZAG_GUARD > 0 checks: the total, each block buffer and the
 * partial block, each the packed triangle and the right-hand side, then
 * each thread's row scratch and trash, placed from the header's layout
 * (#119). */
static const uint64_t CANARY = 0x7ff4ca4a1e5ca4a1u;

static size_t scratch_cells(size_t k);

static void each_guard(const zag_accumulator *st, int write, int *intact)
{
    size_t cells = st->packed + st->k, span = cells + ZAG_GUARD;
    size_t scratch = scratch_cells(st->k), sspan = scratch + ZAG_GUARD;
    size_t nt = st->nthreads, at;
    for (size_t r = 0; r < nt + 2 + nt; ++r) {
        at = r < nt + 2 ? r * span + cells : (nt + 2) * span + (r - nt - 2) * sspan + scratch;
        for (size_t i = 0; i < ZAG_GUARD; ++i) {
            if (write) memcpy(st->workspace + at + i, &CANARY, sizeof CANARY);
            else if (memcmp(st->workspace + at + i, &CANARY, sizeof CANARY) != 0) *intact = 0;
        }
    }
}

static int release(struct counter *c)
{
    for (size_t i = 0; i < GUARD; ++i)
        CHECK(memcmp(c->allocation + c->count + i, &POISON, sizeof POISON) == 0);
    if (c->state && c->state->workspace == c->allocation) {
        int intact = 1;
        each_guard(c->state, 0, &intact);
        CHECK(intact);
    }
    c->state = NULL;
    free(c->allocation);
    c->allocation = NULL;
    return 0;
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
    CHECK(init_ == ZAG_OK); \
    each_guard(&(state), 1, NULL); \
    (counter).state = &(state); } while (0)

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
    return (threads + 2) * (k * (k + 1) / 2 + k + ZAG_GUARD) +
           threads * (scratch_cells(k) + ZAG_GUARD);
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
    /* A Hessian that fits a size_t and a workspace of 64 threads that does
     * not: the threads are capped as by a budget, down to two, rather than
     * the request wrapping round to a small one (#63). */
    if (sizeof(size_t) == 8) {
        const size_t big = 1000000000u;
        CHECK(requested(big, ZAG_MAX_THREADS, SIZE_MAX, &bytes, &used) == 0);
        CHECK(used == 2 && bytes == workspace_cells(big, 2) * sizeof(double));
    }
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
    /* One guard cell past each output. */
    double h[26], rhs[6], grad[] = {4,1,3,2,7,99};
    double original[6];
    h[25] = rhs[5] = 99;
    memcpy(original, grad, sizeof grad);
    zag_finish(&state, h, rhs);
    CHECK(h[25] == 99 && rhs[5] == 99);
    zag_hessian store = {5, h};
    zag_update_gradient(&store, 3, 2.5, grad);
    CHECK(grad[5] == 99);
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
    CHECK(release(&counter) == 0);
    return 0;
}

/* Linear, block (spline-like), factor, block and linear terms, so that each
 * pair of term kinds meets in add_rows, with zeros in the blocks and rows at
 * the factor's base. Small integers keep every product and sum exact. Each
 * array ends in a NaN or an out-of-range code that no read stays clear of
 * unless it stops at the last row. */
enum { brows = 6, bk = 8 };
static const double ones[brows + 1] = {1, 1, 1, 1, 1, 1, NAN};
static const double bdata[3 * brows + 1] = {1, 0, 3, 0, 2, 1, 0, 2, 1, 0, -1, 1,
                                            2, 0, 0, 1, 1, -1, NAN};
static const double cdata[brows + 1] = {0, 1, -1, 2, 0, 1, NAN};
static const double vdata[brows + 1] = {2, -1, 0, 1, 3, -2, NAN};
static const int fdata[brows + 1] = {0, 1, 2, 1, 0, 2, 99};
static const double bw[brows + 1] = {1, 2, 1, 3, 1, 2, NAN};
static const double bz[brows + 1] = {1, -1, 2, 0, 3, 1, NAN};

static void block_terms(zag_term *t, const double *b, const double *c, const double *v,
                        const int *f, size_t start)
{
    t[0] = (zag_term){.offset = 0, .width = 1, .stride = -1, .linear = ones + start};
    t[1] = (zag_term){.offset = 1, .width = 3, .stride = -2, .block = b + start, .nrows = brows};
    t[2] = (zag_term){.offset = 4, .width = 2, .stride = 0, .left = f + start};
    t[3] = (zag_term){.offset = 6, .width = 1, .stride = -2, .block = c + start, .nrows = brows};
    t[4] = (zag_term){.offset = 7, .width = 1, .stride = -1, .linear = v + start};
}

static void block_design(double design[brows][bk])
{
    for (size_t i = 0; i < brows; ++i) {
        const double row[bk] = {1, bdata[i], bdata[brows + i], bdata[2 * brows + i],
                                fdata[i] == 1, fdata[i] == 2, cdata[i], vdata[i]};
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
        CHECK(release(&counter) == 0);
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
 * the global row index and their sums are added in block order. A linear
 * term, a factor, a block and another linear term make 3 listed terms and 3
 * block columns per row, so a block is taken in runs of 546 rows. Nine
 * whole blocks give each of 2 to 8 threads one at once in an OpenMP build,
 * where scratch two threads share shows as a difference from one thread
 * (#119). */
enum { tn = 9 * ZAG_BLOCK_ROWS + 300, tk = 7 };
static double tx[tn], tu[tn], tb[3 * tn], tw[tn], tz[tn];
static int tf[tn];

static void thread_terms(zag_term *t, size_t from)
{
    t[0] = (zag_term){.offset = 0, .width = 1, .stride = -1, .linear = tx + from};
    t[1] = (zag_term){.offset = 1, .width = 2, .stride = 0, .left = tf + from};
    t[2] = (zag_term){.offset = 3, .width = 3, .stride = -2, .block = tb + from, .nrows = tn};
    t[3] = (zag_term){.offset = 6, .width = 1, .stride = -1, .linear = tu + from};
}

static int threads_and_batches(void)
{
    for (size_t i = 0; i < tn; ++i) {
        tx[i] = sin((double)i / 7);
        tu[i] = (double)(i % 17) / 8 - 1;
        tf[i] = (int)((i + i / 5) % 3);
        tw[i] = (double)(i % 11) / 7;
        tz[i] = cos((double)i / 9) + tx[i] / 3;
        double v = (double)((i * 37) % 101) / 100;
        for (size_t c = 0; c < 3; ++c) {
            double d = 1 - fabs(v - 0.5 * (double)c) / 0.5;
            tb[c * tn + i] = d > 0 ? d : 0;
        }
    }
    const size_t cuts[][4] = {{0, tn, tn, tn}, {0, 1000, 2048, tn}, {0, 1023, 1024, tn},
                              {0, 1, 3 * ZAG_BLOCK_ROWS, tn}};
    const unsigned threads[] = {1, 2, 3, 4, 5, 6, 7, 8};
    double h0[tk * tk], r0[tk];
    for (size_t c = 0; c < sizeof cuts / sizeof cuts[0]; ++c) {
        for (size_t t = 0; t < sizeof threads / sizeof threads[0]; ++t) {
            struct counter counter = {0};
            zag_accumulator state;
            zag_set_threads(threads[t]);
            INIT_OK(state, tk, SIZE_MAX, counter);
            CHECK(state.nthreads == threads[t]);
            for (size_t b = 0; b < 3; ++b) {
                size_t from = cuts[c][b], to = cuts[c][b + 1];
                zag_term terms[4];
                thread_terms(terms, from);
                CHECK(zag_add(&state, terms, 4, tw + from, tz + from, to - from) == ZAG_OK);
            }
            CHECK(state.rows_total == tn && state.used == tn % ZAG_BLOCK_ROWS);
            double h[tk * tk], r[tk];
            zag_finish(&state, h, r);
            CHECK(release(&counter) == 0);
            if (c == 0 && t == 0) {
                memcpy(h0, h, sizeof h);
                memcpy(r0, r, sizeof r);
            }
            CHECK(memcmp(h, h0, sizeof h) == 0 && memcmp(r, r0, sizeof r) == 0);
        }
    }
    zag_set_threads(1);
    /* Against X'WX and X'Wz written out, to rounding: the order of the sums
     * differs. */
    static double hs[tk * tk], ha[tk * tk], rs[tk], ra[tk];
    for (size_t i = 0; i < tn; ++i) {
        const double d[tk] = {tx[i], tf[i] == 1, tf[i] == 2, tb[i], tb[tn + i],
                              tb[2 * tn + i], tu[i]};
        for (size_t j = 0; j < tk; ++j) {
            rs[j] += tw[i] * d[j] * tz[i];
            ra[j] += fabs(tw[i] * d[j] * tz[i]);
            for (size_t l = 0; l < tk; ++l) {
                hs[tk * j + l] += tw[i] * d[j] * d[l];
                ha[tk * j + l] += fabs(tw[i] * d[j] * d[l]);
            }
        }
    }
    for (size_t j = 0; j < tk; ++j) {
        CHECK(fabs(r0[j] - rs[j]) <= 1e-12 * ra[j]);
        for (size_t l = 0; l < tk; ++l)
            CHECK(fabs(h0[tk * j + l] - hs[tk * j + l]) <= 1e-12 * ha[tk * j + l] &&
                  h0[tk * j + l] == h0[tk * l + j]);
    }
    return 0;
}

/* An interaction with three non-base left levels and two right ones, so
 * that both indices of a cell move its column; exact values. */
static int wide_interaction(void)
{
    enum { n = 8, k = 7 };
    const double x[n + 1] = {1, 2, -1, 0.5, 1, 2, 1, -1, NAN};
    const int left[n + 1] = {0, 1, 2, 3, 3, 2, 1, 2, 9}, right[n + 1] = {1, 2, 0, 1, 2, 2, 1, 1, 9};
    const double w[n] = {1, 2, 1, 1, 3, 1, 2, 1}, z[n] = {2, -1, 1, 0.5, 1, 3, -2, 1};
    zag_term terms[] = {{.offset = 0, .width = 1, .stride = -1, .linear = x},
                        {.offset = 1, .width = 6, .stride = 2, .left = left, .right = right}};
    double design[n][k] = {{0}};
    for (size_t i = 0; i < n; ++i) {
        design[i][0] = x[i];
        if (left[i] && right[i]) design[i][1 + (left[i] - 1) * 2 + (right[i] - 1)] = 1;
    }
    struct counter counter = {0};
    zag_accumulator state;
    INIT_OK(state, k, SIZE_MAX, counter);
    CHECK(zag_add(&state, terms, 2, w, z, n) == ZAG_OK);
    double h[k * k], rhs[k];
    zag_finish(&state, h, rhs);
    CHECK(release(&counter) == 0);
    const double beta[k] = {0.5, 1, -2, 4, 0.25, -0.5, 8};
    const double base[n + 1] = {0, 1, 0, -1, 0, 2, 0, 1, NAN};
    double out[n + 1];
    out[n] = 42;
    CHECK(zag_eta(terms, 2, beta, base, out, n) == ZAG_OK && out[n] == 42);
    for (size_t j = 0; j < k; ++j) {
        double target = 0;
        for (size_t i = 0; i < n; ++i) target += design[i][j] * w[i] * z[i];
        CHECK(rhs[j] == target);
        for (size_t l = 0; l < k; ++l) {
            target = 0;
            for (size_t i = 0; i < n; ++i) target += design[i][l] * w[i] * design[i][j];
            CHECK(h[k * j + l] == target);
        }
    }
    for (size_t i = 0; i < n; ++i) {
        double target = base[i];
        for (size_t j = 0; j < k; ++j) target += design[i][j] * beta[j];
        CHECK(out[i] == target);
    }
    return 0;
}

/* zag_eta against base + X beta written out; the values are exact. */
static int eta(void)
{
    double design[brows][bk];
    block_design(design);
    const double beta[bk] = {0.5, 1, -2, 0.75, 3, -1, 0.25, 2};
    const double base[brows + 1] = {0.5, -1, 0, 2, 1, -0.5, NAN};
    double out[brows + 1];
    out[brows] = 42;
    zag_term terms[5];
    block_terms(terms, bdata, cdata, vdata, fdata, 0);
    CHECK(zag_eta(terms, 5, beta, base, out, brows) == ZAG_OK);
    CHECK(out[brows] == 42);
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
    static double xs[n + 1], bases[n + 1], etas[n + 1];
    static int codes[n + 1];
    for (size_t i = 0; i < n; ++i) {
        xs[i] = (double)(i % 13) - 6;
        bases[i] = (double)(i % 3);
        codes[i] = (int)(i % 4);
    }
    xs[n] = bases[n] = NAN;
    codes[n] = 1;
    etas[n] = 42;
    zag_term one[] = {{.offset = 0, .width = 1, .stride = -1, .linear = xs},
                      {.offset = 1, .width = 3, .stride = 0, .left = codes}};
    const double coef[] = {0.5, 1, -2, 4};
    CHECK(zag_eta(one, 2, coef, bases, etas, n) == ZAG_OK);
    CHECK(etas[n] == 42);
    for (size_t i = 0; i < n; ++i)
        CHECK(etas[i] == bases[i] + 0.5 * xs[i] + (codes[i] ? coef[codes[i]] : 0));
    /* One row short of a block, a whole block and one row over (#90): the
     * block count rounds up, so no block starts past the last row. A block
     * term is the one that takes end - start as its row count. Every value
     * is a small integer or a half, so each sum is exact in any order. */
    enum { m = ZAG_BLOCK_ROWS + 1 };
    static double lin[m + 1], blk[2 * m], base3[m + 1], eta3[m + 1];
    static int lev[m + 1];
    const double coef3[] = {0.5, 1, -2, 0.25, -1.5};
    for (size_t rows = ZAG_BLOCK_ROWS - 1; rows <= ZAG_BLOCK_ROWS + 1; ++rows) {
        for (size_t i = 0; i < rows; ++i) {
            lin[i] = (double)(i % 7) - 3;
            lev[i] = (int)(i % 3);
            blk[i] = (double)(i % 5);
            blk[rows + i] = (double)(i % 4) - 1;
            base3[i] = (double)(i % 2);
        }
        lin[rows] = base3[rows] = NAN;
        lev[rows] = 1;
        eta3[rows] = 42;
        zag_term three[] = {{.offset = 0, .width = 1, .stride = -1, .linear = lin},
                            {.offset = 1, .width = 2, .stride = 0, .left = lev},
                            {.offset = 3, .width = 2, .stride = -2, .block = blk, .nrows = rows}};
        CHECK(zag_eta(three, 3, coef3, base3, eta3, rows) == ZAG_OK);
        CHECK(eta3[rows] == 42);
        for (size_t i = 0; i < rows; ++i)
            CHECK(eta3[i] == base3[i] + 0.5 * lin[i] + (lev[i] ? coef3[lev[i]] : 0) +
                             0.25 * blk[i] - 1.5 * blk[rows + i]);
    }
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
        double b[3 * brows + 1], c[brows + 1], v[brows + 1], w[brows + 1], z[brows + 1];
        int f[brows + 1];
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
    CHECK(release(&counter) == 0);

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
    CHECK(release(&counter2) == 0);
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
    CHECK(release(&counter) == 0);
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
        CHECK(release(&counter) == 0);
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
    CHECK(release(&counter) == 0);
    return 0;
}

int main(int argc, char **argv)
{
    /* The alloc-failure sweep counts allocations per process and starts the
     * run through `sh -c`, so it fails the shell's own allocations at the
     * same positions (pedrobtz/r-actions#161). This floor, taken in the
     * baseline too, puts every position it sweeps above any the shell
     * reaches (#44). */
    static void *volatile floor_block; /* volatile: the pair is not elided */
    for (int i = 0; i < 4096; ++i) {
        floor_block = malloc(16);
        free(floor_block);
    }
    if (argc == 2 && strcmp(argv[1], "--baseline") == 0) return 0;
    /* The OpenMP build says so, so that a build without it fails rather
     * than running the threads one after another. */
    if (argc == 2 && strcmp(argv[1], "--openmp") == 0) CHECK(zag_openmp_available());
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
    CHECK(wide_interaction() == 0);
    CHECK(eta() == 0);
    CHECK(refusals() == 0);
    CHECK(zag_ctest_cd() == 0);
    CHECK(limits() == 0);
    CHECK(allocation_case(1) == 0);
    CHECK(allocation_case(0) == 0);
    return 0;
}
