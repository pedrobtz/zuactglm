test_that("predict matches predict.glm on both scales", {
  d <- fit_fixture(300L, 9L)
  fit <- act_fit(y ~ t_nominal(a) + t_linear(x), family = poisson(),
                 offset = log(exposure), data = d)
  g <- glm(y ~ a + x, family = poisson(), offset = log(exposure), data = d)
  new <- fit_fixture(50L, 10L)
  # predict.act_fit excludes the offset (a rate per unit exposure), while
  # predict.glm re-evaluates log(exposure) in newdata; subtract it here.
  expect_equal(unname(predict(fit, new, type = "link")),
               unname(predict(g, newdata = new, type = "link")) - log(new$exposure),
               tolerance = 1e-8)
  expect_equal(unname(predict(fit, new, type = "response")) * new$exposure,
               unname(predict(g, newdata = new, type = "response")), tolerance = 1e-8)
})

test_that("an unseen factor level in newdata is refused", {
  d <- fit_fixture(100L, 13L)
  fit <- act_fit(y ~ t_nominal(a) + t_linear(x), family = gaussian(), data = d)
  new <- d[1:3, ]; suppressWarnings(new$a[1] <- "zzz")
  expect_error(predict(fit, new), class = "zuactglm_error_data")
})
