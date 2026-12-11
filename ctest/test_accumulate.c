#include "zag_accumulate.h"
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define CHECK(condition) do { if (!(condition)) { \
    fprintf(stderr, "check failed at line %d: %s\n", __LINE__, #condition); \
    return 1; } } while (0)

struct counter { size_t calls, bytes, fail_at; double *allocation; };

static double *counted_alloc(size_t count, void *context)
{
    struct counter *c = context;
    c->calls++;
    c->bytes += count * sizeof(double);
    if (c->calls == c->fail_at) return NULL;
    c->allocation = malloc(count * sizeof(double));
    return c->allocation;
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
    CHECK(zag_init(&state, 5, SIZE_MAX, counted_alloc, &counter) == ZAG_OK);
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

static int factor_memory(size_t rows, size_t *calls, size_t *bytes)
{
    enum { levels = 1000 };
    struct counter counter = {0};
    zag_accumulator state;
    CHECK(zag_init(&state, levels, SIZE_MAX, counted_alloc, &counter) == ZAG_OK);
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

static int allocation_case(size_t fail, int injected)
{
    struct counter counter = {0};
    counter.fail_at = fail;
    zag_accumulator state;
    zag_status status = zag_init(&state, 2, 80, counted_alloc, &counter);
    if (injected && status == ZAG_MEMORY) {
        CHECK(counter.allocation == NULL && state.workspace == NULL);
        fputs("ZAG_MEMORY\n", stderr);
        return 2;
    }
    CHECK(counter.calls == 1);
    if (fail) {
        CHECK(status == ZAG_MEMORY);
        CHECK(state.workspace == NULL && counter.allocation == NULL);
    } else {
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
    CHECK(zag_init(&state, 2, 81, counted_alloc, &counter) == ZAG_OK);
    free(counter.allocation);
    return 0;
}

int main(int argc, char **argv)
{
    if (argc == 2 && strcmp(argv[1], "--baseline") == 0) return 0;
    if (argc == 2 && strcmp(argv[1], "--alloc") == 0) return allocation_case(0, 1);
    size_t small_calls, large_calls, small_bytes, large_bytes;
    CHECK(equations() == 0);
    CHECK(factor_memory(1, &small_calls, &small_bytes) == 0);
    CHECK(factor_memory(1025, &large_calls, &large_bytes) == 0);
    CHECK(small_calls == 1 && large_calls == small_calls);
    CHECK(small_bytes == (1000u * 1001u + 2u * 1000u) * sizeof(double));
    CHECK(large_bytes == small_bytes);
    CHECK(limits() == 0);
    CHECK(allocation_case(1, 0) == 0);
    CHECK(allocation_case(0, 0) == 0);
    return 0;
}
