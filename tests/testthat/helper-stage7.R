# Fixtures for stage 7 (pricing outputs and tariff export). Shared fixtures and
# formulas live here because test_dir shuffles test files.

# Factor-only Poisson pricing fixture: two nominal terms, one penalised, so a
# tariff export can be repriced from the tables alone.
pricing_fixture <- function(n = 400L, seed = 99L) {
  withr::local_seed(seed)
  d <- data.frame(
    a = factor(sample(letters[1:4], n, TRUE)),
    b = factor(sample(LETTERS[1:3], n, TRUE)),
    exposure = runif(n, 0.5, 1)
  )
  d$y <- rpois(n, 0.3 * d$exposure * exp(0.4 * (d$a == "c") - 0.3 * (d$b == "B")))
  d
}
pricing_form <- y ~ t_nominal(a, penalty = "lasso") + t_nominal(b)

# Fused fixture whose base level merges with neighbours at lambda = 60
# (groups 1 1 1 2 3: a, b merged with the base c).
fused_pricing_fixture <- function(n = 400L, seed = 11L) {
  withr::local_seed(seed)
  f <- factor(sample(letters[1:5], n, TRUE), levels = letters[1:5], ordered = TRUE)
  data.frame(y = rpois(n, exp(0.3 + 0.2 * as.integer(f))),
             f = f, exposure = runif(n, 0.5, 1))
}
fused_pricing_form <- y ~ t_fused(f)

# A penalised factor-only fit on the pricing fixture, for the tariff tests.
tariff_fixture_fit <- function() {
  d <- pricing_fixture()
  fit <- act_fit(pricing_form, family = poisson(), offset = log(exposure),
                 weights = exposure, data = d, lambda = 0.05)
  list(fit = fit, d = d)
}

# Reference FNV-1a-64, written independently of the package: the state is
# eight bytes (least significant first) and the multiply by the FNV prime
# 2^40 + 0x1b3 is done as h * 0x1b3 + (h << 40), byte by byte with carries.
fnv1a64_ref <- function(bytes) {
  h <- c(0x25, 0x23, 0x22, 0x84, 0xe4, 0x9c, 0xf2, 0xcb) # cbf29ce484222325
  for (b in as.integer(bytes)) {
    h[1] <- bitwXor(as.integer(h[1]), b)
    m <- h * 0x1b3
    m[6:8] <- m[6:8] + h[1:3] # h << 40: byte i moves to byte i + 5
    carry <- 0
    for (i in 1:8) { v <- m[i] + carry; h[i] <- v %% 256; carry <- v %/% 256 }
  }
  paste(sprintf("%02x", as.integer(rev(h))), collapse = "")
}

# The tariff hash recomputed from a coefficient vector: FNV-1a-64 over the
# little-endian IEEE-754 bytes of the doubles, in order.
hash_coef_vec <- function(coef) {
  fnv1a64_ref(writeBin(as.numeric(coef), raw(), size = 8L, endian = "little"))
}

# The lift group of each row, independent of act_lift(): ranked by rate,
# largest first, row i of n falls in group ceiling(i g / n), and rows tied on
# the rate go wholly to the group of their block's middle row (#81). A row's
# block runs from rank a + 1 to b, a the rows with a larger rate and b - a
# the rows with its own.
direct_lift_groups <- function(rate, g) {
  n <- length(rate)
  vapply(seq_len(n), function(j) {
    a <- sum(rate > rate[j])
    b <- a + sum(rate == rate[j])
    ceiling(ceiling((a + 1 + b) / 2) * g / n)
  }, 0)
}

# Direct R implementation of the lift table (groups of the predicted rate,
# largest first, ties kept together; expected counts include the offset),
# independent of act_lift().
direct_lift <- function(rate, y, e, expected, g) {
  grp <- direct_lift_groups(rate, g)
  out <- data.frame(group = seq_len(g))
  out$n <- as.integer(tabulate(grp, nbins = g))
  out$exposure <- vapply(seq_len(g), function(i) sum(e[grp == i]), 0)
  out$observed <- vapply(seq_len(g), function(i) sum(y[grp == i]), 0)
  out$predicted <- vapply(seq_len(g), function(i) sum(expected[grp == i]), 0)
  out$lift <- (out$observed / out$exposure) / (sum(y) / sum(e))
  out
}

# Direct R implementation of the ordered Lorenz Gini, independent of
# act_gini(): for each distinct predicted rate in ascending order, the
# cumulative exposure share and observed loss share up to and including it,
# then 1 - 2 x the trapezoid area under those points.
direct_lorenz_gini <- function(rate, y, e) {
  r <- sort(unique(rate))
  x <- 0; l <- 0
  for (v in r) {
    x <- c(x, sum(e[rate <= v]) / sum(e))
    l <- c(l, sum(y[rate <= v]) / sum(y))
  }
  area <- 0
  for (i in 2:length(x)) area <- area + (x[i] - x[i - 1]) * (l[i] + l[i - 1]) / 2
  1 - 2 * area
}

# Nominal lasso fixture: at lambda = 20 the lasso sets level d to zero (the
# base is a, the most exposed level), so the refit must merge d into a (#25).
nominal_drop_fixture <- function(n = 2000L, seed = 99L) {
  withr::local_seed(seed)
  d <- data.frame(a = factor(sample(letters[1:4], n, TRUE, prob = c(.4, .2, .2, .2))),
                  exposure = runif(n, 0.5, 1))
  d$y <- rpois(n, 0.3 * d$exposure * exp(0.6 * (d$a == "c")))
  d
}

# A batch source over d in nb contiguous batches. Contiguous batches keep the
# in-memory row order, so the streamed fit is the in-memory fit to the bit
# (D7), and so must its refit be (#30).
stream_of <- function(d, nb = 4L) {
  force(d)
  function() split(d, rep(seq_len(nb), each = ceiling(nrow(d) / nb), length.out = nrow(d)))
}

# A correctly rounded reader of decimal number text, independent of R's own:
# zujson's vendored yyjson reader works in integer arithmetic with a bignum
# fallback, so it gives the nearest double on every platform (#12).
parse_dbl_exact <- function(txt) {
  stopifnot(is.character(txt), !anyNA(txt), !any(txt == "NA"))
  as.double(zujson::json_parse(paste0("[", paste(txt, collapse = ","), "]")))
}

# Whether R's R_strtod (read.csv, as.numeric) is exact for 17-digit text: it
# accumulates in long double, so it is only when that has a 64-bit mantissa.
# .Machine$longdouble.digits is measured when R starts, so it is 53 under
# valgrind (which runs x87 arithmetic in 64 bits) and on arm64 macOS, and
# absent on a build without long double (#12).
r_parses_17_digits_exactly <- function() {
  isTRUE(.Machine$longdouble.digits >= 64L)
}

# The tables of tariff_fixture_fit() as act_tariff() writes them: file name to
# the data frame its rows come from.
tariff_fixture_tables <- function(fit) {
  rf <- act_refit(fit)
  list(tariff_1_a.csv = act_relativities(fit, "a"),
       tariff_2_b.csv = act_relativities(fit, "b"),
       base_rate.csv = data.frame(
         base_rate = rf$fit$family$linkinv(rf$coefficients[["(Intercept)"]])))
}

# The files of a directory and their bytes, for asserting it is untouched.
dir_snapshot <- function(dir) {
  nm <- sort(list.files(dir, all.files = TRUE, no.. = TRUE))
  stats::setNames(lapply(file.path(dir, nm), function(f) readBin(f, "raw", file.size(f))), nm)
}
