# zuarrow (Suggests) is on r-universe, not CRAN. pak, which the CI installers
# use, ignores `Additional_repositories`, so add the repository here.
local({
  repos <- getOption("repos")
  repos[["pedrobtz"]] <- "https://pedrobtz.r-universe.dev"
  options(repos = repos)
})
