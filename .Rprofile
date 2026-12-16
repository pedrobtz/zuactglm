# zuarrow (Suggests) is on r-universe, not CRAN. pak, which the CI installers
# use, ignores `Additional_repositories`, so add the repository here, keeping
# CRAN, which an unset `repos` would otherwise lose.
local({
  repos <- getOption("repos")
  if (is.null(repos)) repos <- character()
  if (is.na(repos["CRAN"]) || identical(unname(repos["CRAN"]), "@CRAN@")) {
    repos[["CRAN"]] <- "https://cloud.r-project.org"
  }
  repos[["pedrobtz"]] <- "https://pedrobtz.r-universe.dev"
  options(repos = repos)
})
