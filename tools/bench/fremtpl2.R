# The first two performance targets of design §8 on freMTPL2freq, run by the
# dispatch-only `bench` job of .github/workflows/compare.yaml:
#   the case study's ten-term Poisson model, a 50-λ path   < 10 s
#   the same, five-fold cross-validation                    < 60 s
# The targets are for 8 cores, so they are scaled by 8 / cores on the runner
# (D24). The script prints the times, the thread count and the peak memory,
# writes them to the job summary, and stops when a scaled target is missed.

library(zuactglm)
source(file.path("tools", "fremtpl2-data.R"))

d <- fremtpl2_prepare(fremtpl2_load()$freq)
cores <- parallel::detectCores()
info <- zuactglm_info()
cat(sprintf("rows %d, cores %d, OpenMP %s, OpenMP maximum %d threads\n", nrow(d), cores,
            info$openmp, info$omp_max_threads))

# Peak resident memory of this process so far, from Linux's /proc.
peak_mb <- function() {
  if (!file.exists("/proc/self/status")) return(NA_real_)
  line <- grep("^VmHWM:", readLines("/proc/self/status"), value = TRUE)
  as.numeric(gsub("[^0-9]", "", line)) / 1024
}

time_it <- function(expr) unname(system.time(expr)[["elapsed"]])
t_path <- time_it(path <- act_fit(fremtpl2_formula, family = poisson(),
                                  offset = log(Exposure), data = d,
                                  lambda = "path", nlambda = 50,
                                  inner_maxit = fremtpl2_inner_maxit))
mem_path <- peak_mb()
threads <- path$threads # the count the fit resolved and used (D14)
cat(sprintf("50-λ path: %.1f s on %d threads, peak memory %.0f MB\n", t_path, threads, mem_path))
t_cv <- time_it(cv <- act_fit(fremtpl2_formula, family = poisson(),
                              offset = log(Exposure), data = d, lambda = "cv",
                              group = IDpol, k = 5, nlambda = 50,
                              inner_maxit = fremtpl2_inner_maxit))
mem_cv <- peak_mb()
cat(sprintf("5-fold CV: %.1f s on %d threads, peak memory %.0f MB\n", t_cv, cv$threads, mem_cv))

scale <- 8 / cores
res <- data.frame(
  case = c("freMTPL2freq, Poisson, 10 terms, 50-λ path", "Same, 5-fold CV"),
  target_8_cores = c(10, 60),
  target_runner = c(10, 60) * scale,
  seconds = round(c(t_path, t_cv), 1),
  peak_mb = round(c(mem_path, mem_cv))
)
res$met <- res$seconds < res$target_runner
print(res, row.names = FALSE)

summary_file <- Sys.getenv("GITHUB_STEP_SUMMARY")
if (nzchar(summary_file)) {
  lines <- c(
    sprintf("## §8 benchmarks (%s, %d cores, %d threads, R %s)",
            format(Sys.Date()), cores, threads, getRversion()),
    "",
    "| Case | Target (8 cores) | Target (runner) | Seconds | Peak MB | Met |",
    "| --- | --- | --- | --- | --- | --- |",
    sprintf("| %s | %g s | %.1f s | %.1f | %.0f | %s |", res$case, res$target_8_cores,
            res$target_runner, res$seconds, res$peak_mb, ifelse(res$met, "yes", "no"))
  )
  cat(lines, file = summary_file, sep = "\n", append = TRUE)
}

if (!all(res$met))
  stop(sprintf("§8 target missed on %d cores: %s", cores,
               paste(sprintf("%s %.1f s > %.1f s", res$case, res$seconds,
                             res$target_runner)[!res$met], collapse = "; ")))
cat("tools/bench/fremtpl2.R: every target met\n")
