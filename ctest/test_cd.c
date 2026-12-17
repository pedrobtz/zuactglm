#include "zag_cd.h"
#include <math.h>
#include <stdio.h>
#include <string.h>

#define CHECK(condition) do { if (!(condition)) { \
    fprintf(stderr, "check failed at line %d: %s\n", __LINE__, #condition); \
    return 1; } } while (0)

enum { K = 3 };

static double objective(const double *h, const double *g, const double *la,
                        const double *ri, const double *b)
{
    double v = 0;
    for (size_t j = 0; j < K; ++j) {
        double hb = 0;
        for (size_t i = 0; i < K; ++i) hb += h[K * j + i] * b[i];
        v += 0.5 * b[j] * hb - g[j] * b[j] + la[j] * fabs(b[j]) + 0.5 * ri[j] * b[j] * b[j];
    }
    return v;
}

/* Gaussian elimination with partial pivoting on the n x n row-major a. */
static int solve(size_t n, double a[K][K], double *y)
{
    for (size_t c = 0; c < n; ++c) {
        size_t p = c;
        for (size_t r = c + 1; r < n; ++r)
            if (fabs(a[r][c]) > fabs(a[p][c])) p = r;
        if (a[p][c] == 0) return 0;
        for (size_t j = 0; j < n; ++j) { double t = a[c][j]; a[c][j] = a[p][j]; a[p][j] = t; }
        double t = y[c]; y[c] = y[p]; y[p] = t;
        for (size_t r = c + 1; r < n; ++r) {
            double f = a[r][c] / a[c][c];
            for (size_t j = c; j < n; ++j) a[r][j] -= f * a[c][j];
            y[r] -= f * y[c];
        }
    }
    for (size_t c = n; c-- > 0;) {
        for (size_t j = c + 1; j < n; ++j) y[c] -= a[c][j] * y[j];
        y[c] /= a[c][c];
    }
    return 1;
}

/* The brute-force oracle of design D16, as tests/testthat/helper-inner-
 * oracle.R does it in R: each coordinate at zero, at a finite bound, or free
 * with a fixed sign; the free block solved with the fixed coordinates moved
 * to the right-hand side; the feasible, sign-consistent candidate of least
 * objective kept. It chooses by objective alone and shares nothing with
 * zag_cd's sweeps or its KKT test. */
static double oracle(const double *h, const double *g, const double *la,
                     const double *ri, const double *lo, const double *hi,
                     double *best)
{
    double best_value = INFINITY;
    int patterns = 1;
    for (int j = 0; j < K; ++j) patterns *= 5;
    for (int p = 0; p < patterns; ++p) {
        int state[K], code = p, ok = 1;
        double b[K] = {0};
        for (int j = 0; j < K; ++j) { state[j] = code % 5; code /= 5; }
        size_t free_index[K], nfree = 0;
        for (int j = 0; j < K && ok; ++j) {
            if (state[j] == 0) ok = lo[j] <= 0 && hi[j] >= 0;
            else if (state[j] == 1) { ok = isfinite(lo[j]); b[j] = lo[j]; }
            else if (state[j] == 2) { ok = isfinite(hi[j]); b[j] = hi[j]; }
            else free_index[nfree++] = (size_t)j;
        }
        if (!ok) continue;
        double a[K][K], y[K];
        for (size_t r = 0; r < nfree; ++r) {
            size_t j = free_index[r];
            double sign = state[j] == 3 ? 1 : -1;
            y[r] = g[j] - la[j] * sign;
            for (size_t i = 0; i < K; ++i) y[r] -= h[K * j + i] * b[i];
            for (size_t c = 0; c < nfree; ++c)
                a[r][c] = h[K * j + free_index[c]] + (c == r ? ri[j] : 0);
        }
        if (nfree && !solve(nfree, a, y)) continue;
        for (size_t r = 0; r < nfree && ok; ++r) {
            size_t j = free_index[r];
            b[j] = y[r];
            ok = (state[j] == 3 ? b[j] > 0 : b[j] < 0) && b[j] >= lo[j] && b[j] <= hi[j];
        }
        if (!ok) continue;
        double v = objective(h, g, la, ri, b);
        if (v < best_value) { best_value = v; memcpy(best, b, sizeof b); }
    }
    return best_value;
}

/* The largest KKT residual, written as the distance from zero to the
 * interval s + lasso * d|b| + N(b), N the normal cone of [lo, hi] at b,
 * rather than as the cases zag_cd.c takes. */
static double kkt_oracle(const double *h, const double *g, const double *la,
                         const double *ri, const double *lo, const double *hi,
                         const double *b)
{
    double worst = 0;
    for (size_t j = 0; j < K; ++j) {
        double s = -g[j] + ri[j] * b[j];
        for (size_t i = 0; i < K; ++i) s += h[K * j + i] * b[i];
        double low = b[j] > 0 ? la[j] : -la[j], high = b[j] < 0 ? -la[j] : la[j];
        low += s; high += s;
        if (b[j] <= lo[j]) low = -INFINITY;
        if (b[j] >= hi[j]) high = INFINITY;
        double d = low > 0 ? low : (high < 0 ? -high : 0);
        if (d > worst) worst = d;
    }
    return worst;
}

struct problem { double g[K], la[K], ri[K], lo[K], hi[K]; };

/* One NaN past each input, so a read past k poisons the result. */
static const double h[K * K + 1] = {4, 1, 0.5, 1, 3, -1, 0.5, -1, 2, NAN};

/* Inputs are copied with a cell past their end and the outputs carry a
 * guard cell that must survive, so a loop that runs past k is caught: a
 * NaN after g, and after the weights and bounds the values of a free,
 * unpenalised coordinate, so that a residual read past k is finite and
 * large (fmax() would drop a NaN). */
static int run(const struct problem *p, const double *start, size_t maxit,
               double *beta, size_t *sweeps, int *converged, double *kkt)
{
    const double guard = 12345;
    double r[K + 1], b[K + 1], sc[K + 1], in[5][K + 1];
    const double *from[5] = {p->g, p->la, p->ri, p->lo, p->hi};
    const double past[5] = {NAN, 0, 0, -INFINITY, INFINITY};
    for (size_t i = 0; i < 5; ++i) {
        memcpy(in[i], from[i], K * sizeof(double));
        in[i][K] = past[i];
    }
    if (start) memcpy(b, start, K * sizeof(double));
    else memset(b, 0, K * sizeof(double));
    b[K] = r[K] = sc[K] = guard;
    *kkt = zag_cd(&(zag_hessian){K, h}, in[0], in[1], in[2], in[3], in[4], b, r, sc, maxit, 1e-14,
                  sweeps, converged);
    CHECK(b[K] == guard && r[K] == guard && sc[K] == guard);
    memcpy(beta, b, K * sizeof(double));
    double expect = kkt_oracle(h, p->g, p->la, p->ri, p->lo, p->hi, beta);
    CHECK(fabs(*kkt - expect) <= 1e-12 * (1 + expect));
    return 0;
}

int zag_ctest_cd(void)
{
    const double inf = INFINITY;
    /* Free; lasso zeroing a coordinate; zero bounds binding at b = 0 from
     * above and below (the two b == 0 branches of kkt_violation), pushed
     * past the bound and held there by the lasso alone; a non-zero
     * lower bound binding while the others stay free and coupled to it;
     * ridge with a bound; the last two again with a lasso weight on the
     * coordinates at a non-zero bound. */
    const struct problem cases[] = {
        {{1, -2, 3}, {0, 0, 0}, {0, 0, 0}, {-inf, -inf, -inf}, {inf, inf, inf}},
        {{1, -2, 0.2}, {0.5, 1, 0.5}, {0, 0, 0}, {-inf, -inf, -inf}, {inf, inf, inf}},
        {{4, -3, 1}, {0, 0, 0.1}, {0, 0, 0}, {-inf, 0, -inf}, {0, inf, inf}},
        {{0.1, -0.05, 1}, {0.3, 0.2, 0.1}, {0, 0, 0}, {-inf, 0, -inf}, {0, inf, inf}},
        {{-20, 2, 1}, {0, 0.2, 0}, {0, 0, 0}, {-1, -inf, -inf}, {inf, inf, inf}},
        {{-20, 2, 1}, {0.3, 0.2, 0}, {0, 0, 0}, {-1, -inf, -inf}, {inf, inf, inf}},
        {{3, 1, -4}, {0.1, 0, 0}, {1, 0, 2}, {-inf, -inf, -0.5}, {inf, 0.25, inf}},
        {{3, 1, -4}, {0.1, 0.2, 0.3}, {1, 0, 2}, {-inf, -inf, -0.5}, {inf, 0.25, inf}},
    };
    const size_t ncases = sizeof cases / sizeof cases[0];
    int seen_hi_zero = 0, seen_lo_zero = 0, seen_nonzero_bound = 0, seen_zero = 0;
    for (size_t c = 0; c < ncases; ++c) {
        const struct problem *p = &cases[c];
        double beta[K], best[K], kkt;
        size_t sweeps;
        int converged;
        CHECK(run(p, NULL, 100000, beta, &sweeps, &converged, &kkt) == 0);
        CHECK(converged == 1 && kkt <= 1e-10);
        double v = oracle(h, p->g, p->la, p->ri, p->lo, p->hi, best);
        CHECK(isfinite(v));
        for (size_t j = 0; j < K; ++j) {
            CHECK(fabs(beta[j] - best[j]) <= 1e-9);
            CHECK((beta[j] == 0) == (best[j] == 0));
            CHECK((beta[j] == p->lo[j]) == (best[j] == p->lo[j]));
            CHECK((beta[j] == p->hi[j]) == (best[j] == p->hi[j]));
            seen_zero |= beta[j] == 0 && p->la[j] > 0;
            seen_hi_zero |= beta[j] == 0 && p->hi[j] == 0;
            seen_lo_zero |= beta[j] == 0 && p->lo[j] == 0;
            seen_nonzero_bound |= beta[j] != 0 && (beta[j] == p->lo[j] || beta[j] == p->hi[j]);
        }
        CHECK(objective(h, p->g, p->la, p->ri, beta) <= v + 1e-12);

        /* A start at the solution stops after one sweep. */
        double again[K];
        CHECK(run(p, beta, 100000, again, &sweeps, &converged, &kkt) == 0);
        CHECK(sweeps == 1 && converged == 1);

        /* inner_maxit straddled from zero: the sweeps the solve takes,
         * one fewer stops unconverged, one more changes nothing (#37). */
        size_t need;
        CHECK(run(p, NULL, 100000, beta, &need, &converged, &kkt) == 0);
        CHECK(need > 1);
        double at[K], above[K], below[K];
        CHECK(run(p, NULL, need - 1, below, &sweeps, &converged, &kkt) == 0);
        CHECK(sweeps == need - 1 && converged == 0);
        CHECK(run(p, NULL, need, at, &sweeps, &converged, &kkt) == 0);
        CHECK(sweeps == need && converged == 1 && memcmp(at, beta, sizeof at) == 0);
        CHECK(run(p, NULL, need + 1, above, &sweeps, &converged, &kkt) == 0);
        CHECK(sweeps == need && converged == 1 && memcmp(above, beta, sizeof above) == 0);

        /* After one sweep the residual is generally not zero; the returned
         * value still equals the oracle's (checked in run()). */
        CHECK(run(p, NULL, 1, below, &sweeps, &converged, &kkt) == 0);
        CHECK(sweeps == 1);

        /* With no sweep the residual is the start's: each coordinate moved
         * in turn to its bounds, to zero and either side of the solution. */
        for (size_t j = 0; j < K; ++j) {
            const double moves[] = {p->lo[j], p->hi[j], 0, beta[j] + 0.25, beta[j] - 0.25};
            for (size_t m = 0; m < 5; ++m) {
                double point[K], out[K];
                memcpy(point, beta, sizeof point);
                if (!isfinite(moves[m]) || moves[m] < p->lo[j] || moves[m] > p->hi[j]) continue;
                point[j] = moves[m];
                CHECK(run(p, point, 0, out, &sweeps, &converged, &kkt) == 0);
                CHECK(sweeps == 0 && converged == 0 && memcmp(out, point, sizeof out) == 0);
            }
        }
    }
    CHECK(seen_zero && seen_hi_zero && seen_lo_zero && seen_nonzero_bound);

    /* With a diagonal Hessian each coordinate's residual is its own, so a
     * coordinate at a non-zero bound with a lasso weight, pulled back off
     * it by 0.15, sets the largest residual alone: at the lower and at the
     * upper bound. */
    const double diag[K * K] = {2, 0, 0, 0, 2, 0, 0, 0, 2};
    const double la[K] = {0, 0, 0.3}, ri[K] = {0, 0, 0};
    const double lo[K] = {-inf, -inf, -0.5}, hi[K] = {inf, inf, 0.5};
    const double gs[2][K] = {{0, 0, -1.15}, {0, 0, 1.15}};
    for (size_t side = 0; side < 2; ++side) {
        double b[K] = {0, 0, side ? 0.5 : -0.5}, r[K], sc[K];
        size_t sweeps;
        int converged;
        double kkt = zag_cd(&(zag_hessian){K, diag}, gs[side], la, ri, lo, hi, b, r, sc, 0, 1e-14,
                            &sweeps, &converged);
        CHECK(fabs(kkt - 0.15) <= 1e-15);
        CHECK(fabs(kkt - kkt_oracle(diag, gs[side], la, ri, lo, hi, b)) <= 1e-15);
    }

    /* A zero diagonal (#66): the coordinate of an all-zero column of X'WX
     * has no curvature and a zero gradient, so its objective is flat. It
     * takes the projection of 0 onto its bounds, also when they pin it
     * (lo = hi = 0) or exclude 0, with and without a lasso weight, and the
     * other coordinates their own minimisers, g_j / H_jj. It used to be 0 / 0,
     * NaN, reported as converged with a residual of 0. */
    const double hz[K * K] = {2, 0, 0, 0, 0, 0, 0, 0, 4};
    const double gz[K] = {1, 0, -3};
    const double zlo[4] = {-inf, 0, 0.5, -2}, zhi[4] = {inf, 0, 2, -0.5};
    const double zat[4] = {0, 0, 0.5, -0.5};
    for (size_t c = 0; c < 4; ++c)
        for (size_t pen = 0; pen < 2; ++pen) {
            const double zla[K] = {0, pen ? 0.5 : 0, 0}, zri[K] = {0, 0, 0};
            const double l3[K] = {-inf, zlo[c], -inf}, h3[K] = {inf, zhi[c], inf};
            double b[K] = {0, 0, 0}, r[K], sc[K];
            size_t sweeps;
            int converged;
            double kkt = zag_cd(&(zag_hessian){K, hz}, gz, zla, zri, l3, h3, b, r, sc, 100, 1e-14, &sweeps,
                                &converged);
            CHECK(converged == 1 && kkt == 0);
            CHECK(b[0] == 0.5 && b[1] == zat[c] && b[2] == -0.75);
            CHECK(kkt_oracle(hz, gz, zla, zri, l3, h3, b) == 0);
        }

    /* A NaN in the gradient or the Hessian, or a start that is not finite,
     * gives a non-finite coefficient: never converged, and a NaN residual
     * rather than the 0 that fmax() would make of it (#66). */
    {
        const double gn[K] = {1, NAN, -3}, hn[K * K] = {2, 0, 0, 0, NAN, 0, 0, 0, 4};
        const double zla[K] = {0, 0, 0}, zri[K] = {0, 0, 0};
        const double l3[K] = {-inf, -inf, -inf}, h3[K] = {inf, inf, inf};
        const double *hs[3] = {diag, hn, diag}, *gs3[3] = {gn, gz, gz};
        for (size_t c = 0; c < 3; ++c) {
            double b[K] = {0, c == 2 ? INFINITY : 0, 0}, r[K], sc[K];
            size_t sweeps;
            int converged;
            double kkt = zag_cd(&(zag_hessian){K, hs[c]}, gs3[c], zla, zri, l3, h3, b, r, sc, 100, 1e-14,
                                &sweeps, &converged);
            CHECK(converged == 0 && isnan(kkt));
            CHECK(sweeps == 1);
        }
    }

    /* The stop rule is relative (D26, #103): a step is measured against
     * tol * (|b_j| + s_j), s_j = min(1, sqrt(H_00 / H_jj)). Two lasso
     * coordinates correlated at 0.9998, their columns multiplied by m
     * (H -> D H D, g -> D g, lasso -> D lasso, D = diag(1, m, m)), have the
     * solution b / D of the unscaled problem's oracle b, and the rule is
     * the same at every m: the solve takes the same sweeps to within 1 %
     * and lands within 1e-10 relative. The absolute rule took 48 787 sweeps
     * at m = 1e6 against 71 817 at m = 1, and stopped 3.3e-9 away. */
    {
        const double hc[K * K] = {4, 1, 1, 1, 3, 2.9994, 1, 2.9994, 3};
        const double gc[K] = {1, 2, 1.5}, lc[K] = {0, 0.05, 0.05}, zri[K] = {0, 0, 0};
        const double l3[K] = {-inf, -inf, -inf}, h3[K] = {inf, inf, inf};
        double best[K];
        CHECK(isfinite(oracle(hc, gc, lc, zri, l3, h3, best)));
        CHECK(best[1] != 0 && best[2] != 0);
        const double ms[4] = {1, 1e-7, 1e2, 1e6};
        size_t at_one = 0;
        for (size_t c = 0; c < 4; ++c) {
            const double dm[K] = {1, ms[c], ms[c]};
            double hm[K * K], gm[K], lm[K], b[K] = {0, 0, 0}, r[K], sc[K];
            for (size_t j = 0; j < K; ++j) {
                gm[j] = dm[j] * gc[j];
                lm[j] = dm[j] * lc[j];
                for (size_t i = 0; i < K; ++i) hm[K * j + i] = dm[i] * hc[K * j + i] * dm[j];
            }
            size_t sweeps;
            int converged;
            zag_cd(&(zag_hessian){K, hm}, gm, lm, zri, l3, h3, b, r, sc, 100000, 1e-14, &sweeps, &converged);
            CHECK(converged == 1);
            if (c == 0) at_one = sweeps;
            CHECK(100 * (sweeps > at_one ? sweeps - at_one : at_one - sweeps) <= at_one);
            for (size_t j = 0; j < K; ++j)
                CHECK(fabs(b[j] - best[j] / dm[j]) <= 1e-10 * fabs(best[j] / dm[j]));
        }
    }
    return 0;
}
