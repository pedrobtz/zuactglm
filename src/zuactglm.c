#define R_NO_REMAP
#include <Rinternals.h>
#include <R_ext/Rdynload.h>
#include <R_ext/Visibility.h>
#include <stdio.h>
#ifndef _WIN32
#include <sys/types.h>
#include <unistd.h>
#endif

static SEXP zag_build_flags(void)
{
    return Rf_mkString(ZAG_BUILD_FLAGS);
}

/* Whether this process is a fork of the one that loaded the package: its
 * process id differs from the one recorded at load (#108, D14). A forked
 * child runs one thread, since an OpenMP runtime's state does not survive
 * a fork. Windows has no fork, so no process is ever a forked child. */
#ifndef _WIN32
static pid_t zag_load_pid = 0;
#endif

static SEXP zag_forked(void)
{
#ifdef _WIN32
    return Rf_ScalarLogical(FALSE);
#else
    return Rf_ScalarLogical(getpid() != zag_load_pid);
#endif
}

/* "%.17g" text of each double, NA where it is NA or not finite (#141).
 * C's snprintf(), not R's sprintf(): R for Windows formats through its
 * bundled trio, which computes digits in long double, and on Windows arm64
 * long double is a plain double, so R's 16th and 17th digits are wrong
 * there (0.1 comes out as "0.1", 2^53 - 1 as "9007199254740992"). The C
 * library's printf (glibc, macOS, the UCRT) writes them exactly, so the
 * text is the same on every platform. 32 bytes hold any "%.17g". */
static SEXP zag_format17(SEXP x)
{
    R_xlen_t n = XLENGTH(x);
    const double *v = REAL(x);
    SEXP out = PROTECT(Rf_allocVector(STRSXP, n));
    char buf[32];
    for (R_xlen_t i = 0; i < n; i++) {
        if (!R_FINITE(v[i])) {
            SET_STRING_ELT(out, i, NA_STRING);
            continue;
        }
        snprintf(buf, sizeof buf, "%.17g", v[i]);
        SET_STRING_ELT(out, i, Rf_mkChar(buf));
    }
    UNPROTECT(1);
    return out;
}

SEXP zag_accumulate(SEXP widths, SEXP strides, SEXP batches, SEXP budget, SEXP threads);
SEXP zag_accumulate_rows(SEXP widths, SEXP strides, SEXP cols, SEXP weights, SEXP responses,
                         SEXP batch_rows, SEXP budget, SEXP threads);
SEXP zag_eta_rows(SEXP widths, SEXP strides, SEXP cols, SEXP beta, SEXP base, SEXP threads);
SEXP zag_family_mu(SEXP code, SEXP eta, SEXP threads);
SEXP zag_family_wz(SEXP code, SEXP y, SEXP wk, SEXP offset, SEXP eta, SEXP mu, SEXP threads);
SEXP zag_family_dev(SEXP code, SEXP y, SEXP mu, SEXP wt, SEXP threads);
SEXP zag_map_quadratic(SEXP map, SEXP hessian, SEXP rhs);
SEXP zag_matvec(SEXP a, SEXP x);
SEXP zag_thread_info(void);
SEXP zag_solve(SEXP hessian, SEXP rhs);
SEXP zag_inner(SEXP hessian, SEXP rhs, SEXP quad, SEXP lasso, SEXP ridge, SEXP lo, SEXP hi,
                SEXP maxit, SEXP tol, SEXP start);
SEXP zag_hash(SEXP parts);
SEXP zag_key_folds(SEXP keys, SEXP k);

static const R_CallMethodDef call_methods[] = {
    {"zag_build_flags", (DL_FUNC) &zag_build_flags, 0},
    {"zag_forked", (DL_FUNC) &zag_forked, 0},
    {"zag_accumulate", (DL_FUNC) &zag_accumulate, 5},
    {"zag_accumulate_rows", (DL_FUNC) &zag_accumulate_rows, 8},
    {"zag_eta_rows", (DL_FUNC) &zag_eta_rows, 6},
    {"zag_family_mu", (DL_FUNC) &zag_family_mu, 3},
    {"zag_family_wz", (DL_FUNC) &zag_family_wz, 7},
    {"zag_family_dev", (DL_FUNC) &zag_family_dev, 5},
    {"zag_map_quadratic", (DL_FUNC) &zag_map_quadratic, 3},
    {"zag_matvec", (DL_FUNC) &zag_matvec, 2},
    {"zag_thread_info", (DL_FUNC) &zag_thread_info, 0},
    {"zag_solve", (DL_FUNC) &zag_solve, 2},
    {"zag_inner", (DL_FUNC) &zag_inner, 10},
    {"zag_hash", (DL_FUNC) &zag_hash, 1},
    {"zag_key_folds", (DL_FUNC) &zag_key_folds, 2},
    {"zag_format17", (DL_FUNC) &zag_format17, 1},
    {NULL, NULL, 0}
};

void attribute_visible R_init_zuactglm(DllInfo *dll)
{
#ifndef _WIN32
    zag_load_pid = getpid();
#endif
    R_registerRoutines(dll, NULL, call_methods, NULL, NULL);
    R_useDynamicSymbols(dll, FALSE);
    R_forceSymbols(dll, TRUE);
}
