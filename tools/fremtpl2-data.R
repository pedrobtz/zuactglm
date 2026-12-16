# freMTPL2 for the case study (design §9 Data, D17, D24): downloaded at the
# pinned CASdatasets commit with base R, checked by md5, never shipped.
# Sourced by tools/compare/fremtpl2.R and tools/bench/fremtpl2.R; the README
# shows the same steps. Credit: Dutang and Charpentier, CASdatasets
# (doi:10.57745/P0KHAG).

fremtpl2_sha <- "8a37c3c34990260d5ac374e3b0e0271b2f076413"
fremtpl2_md5 <- c(freMTPL2freq = "b67f5cf5849b5744b2ce1bc945e4dcc6",
                  freMTPL2sev = "b1451983f587a51f612abf5e12863f06")

# Both tables, from `dir` when the files there match their md5 sums (the CI
# cache, keyed by the SHA), else downloaded into it first.
fremtpl2_load <- function(dir = Sys.getenv("FREMTPL2_DIR", file.path(tempdir(), "fremtpl2"))) {
  dir <- path.expand(dir)
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  env <- new.env()
  for (name in names(fremtpl2_md5)) {
    file <- file.path(dir, paste0(name, ".rda"))
    if (!file.exists(file) || unname(tools::md5sum(file)) != fremtpl2_md5[[name]]) {
      url <- sprintf("https://github.com/dutangc/CASdatasets/raw/%s/data/%s.rda",
                     fremtpl2_sha, name)
      utils::download.file(url, file, mode = "wb", quiet = TRUE)
    }
    if (unname(tools::md5sum(file)) != fremtpl2_md5[[name]])
      stop(sprintf("%s.rda does not match its md5 at CASdatasets %s", name, fremtpl2_sha))
    load(file, envir = env)
  }
  list(freq = env$freMTPL2freq, sev = env$freMTPL2sev)
}

# The case study's columns (D24). Exposure is capped at one year, as in the
# published work. Driver age is capped at 90 and split at 30 into two fused
# terms that share the base level "30", so the curve is free below 30 and
# monotone increasing above it: with bonus-malus in the model, frequency
# rises with age after 30. Vehicle age is capped at 20 for its spline,
# bonus-malus at 150, vehicle power at 12; Area is ordered A to F;
# Density enters as its logarithm. Hand bands give the traditional model.
fremtpl2_prepare <- function(freq) {
  d <- freq
  d$Exposure <- pmin(d$Exposure, 1)
  age <- pmin(d$DrivAge, 90L)
  d$AgeYoung <- factor(pmin(age, 30L), levels = 18:30, ordered = TRUE)
  d$AgeOld <- factor(pmax(age, 30L), levels = 30:90, ordered = TRUE)
  d$VehAge <- pmin(d$VehAge, 20L)
  d$BonusMalus <- pmin(d$BonusMalus, 150L)
  d$Power <- factor(pmin(d$VehPower, 12L), levels = 4:12, ordered = TRUE)
  d$Area <- factor(d$Area, levels = LETTERS[1:6], ordered = TRUE)
  d$LogDensity <- log(d$Density)
  d$AgeBand <- cut(d$DrivAge, c(17, 20, 25, 30, 40, 50, 60, 70, Inf),
                   labels = c("18-20", "21-25", "26-30", "31-40", "41-50",
                              "51-60", "61-70", "71+"))
  d$VehAgeBand <- cut(d$VehAge, c(-1, 0, 2, 5, 10, Inf),
                      labels = c("0", "1-2", "3-5", "6-10", "11+"))
  d$PowerBand <- cut(d$VehPower, c(3, 5, 7, 9, Inf),
                     labels = c("4-5", "6-7", "8-9", "10+"))
  d
}

# The case study's frequency model: ten terms (§8, §11).
fremtpl2_formula <- ClaimNb ~ t_fused(AgeYoung, base = "30") +
  t_fused(AgeOld, base = "30", monotone = "increasing") +
  t_spline(VehAge) + t_linear(BonusMalus) +
  t_nominal(Region, penalty = "lasso") + t_fused(Area) + t_fused(Power) +
  t_nominal(VehBrand, penalty = "lasso") + t_nominal(VehGas) + t_linear(LogDensity)

# Coordinate-descent sweeps per inner step for the case study's fits: the
# default 1000 leaves the 61-level fused age term short of its optimum, and
# that is not yet an error (#37).
fremtpl2_inner_maxit <- 10000L

# The traditional model: hand bands, no penalty.
fremtpl2_hand_formula <- ClaimNb ~ t_nominal(AgeBand) + t_nominal(VehAgeBand) +
  t_linear(BonusMalus) + t_nominal(Region) + t_nominal(Area) +
  t_nominal(PowerBand) + t_nominal(VehBrand) + t_nominal(VehGas) +
  t_linear(LogDensity)
