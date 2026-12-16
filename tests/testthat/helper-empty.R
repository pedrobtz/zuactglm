# Fixtures for empty factor levels (#36): declared levels with no kept rows.

# Ordered factor a..f whose level c has no rows; b is more exposed than d, so
# under the rule c joins b. g is the same factor unordered.
empty_fixture <- function(n = 2000L, seed = 36L) {
  withr::local_seed(seed)
  lv <- letters[1:6]
  f <- factor(sample(lv[-3], n, TRUE, prob = c(.3, .3, .2, .1, .1)),
              levels = lv, ordered = TRUE)
  d <- data.frame(f = f, g = factor(as.character(f), levels = lv),
                  exposure = stats::runif(n, 0.2, 1))
  eff <- c(a = 0, b = 0.2, c = 0.3, d = 0.5, e = 0.7, f = 0.9)
  d$y <- stats::rpois(n, d$exposure * exp(eff[as.character(f)]))
  d
}

# Rows per level fixed by hand, so the rule's ties and runs are exact: a 60
# (the base), b 30, c none, d 30, e and f none, g 40, h none. c ties between
# b and d and goes toward the base (b); the run e, f joins g, the more exposed
# neighbour; h, at the end, joins g, its only neighbour.
empty_rule_fixture <- function(seed = 361L) {
  withr::local_seed(seed)
  counts <- c(a = 60L, b = 30L, c = 0L, d = 30L, e = 0L, f = 0L, g = 40L, h = 0L)
  lv <- names(counts)
  f <- factor(rep(lv, counts), levels = lv, ordered = TRUE)
  d <- data.frame(f = f, exposure = stats::runif(length(f), 0.5, 1))
  eff <- c(a = 0, b = 0.3, c = 0, d = 0.6, e = 0, f = 0, g = 0.9, h = 0)
  d$y <- stats::rpois(nrow(d), d$exposure * exp(eff[as.character(f)]))
  d
}

# The level each declared level of a fused fit prices as, read from
# predict() on one new row per level.
level_predictions <- function(fit, levels, var = "f", ordered = TRUE) {
  nd <- data.frame(factor(levels, levels = levels, ordered = ordered), exposure = 1)
  names(nd)[1] <- var
  stats::setNames(predict(fit, nd), levels)
}

# A factor collapsed by a level map (raw level -> the level it prices as),
# as the glm() oracle sees it.
collapse_levels <- function(f, map) {
  factor(unname(map[as.character(f)]), levels = unique(unname(map[levels(f)])))
}
