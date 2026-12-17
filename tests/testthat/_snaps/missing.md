# act_refit() keeps a live indicator whose slope the lasso dropped (#58)

    Code
      act_tariff(fit, dir)
    Condition
      Error:
      ! a tariff has level tables only; the missing-value indicator of x has none

# without a missing value in the fit, predict() refuses one, naming the term (#41)

    Code
      predict(fit, nd)
    Condition
      Error:
      ! newdata has a level unseen in the fit: f

# predict() gives a numeric term the fit's indicator, one NA term (#58)

    Code
      predict(fit, data.frame(x1 = c(0.5, 1), x2 = c(NA, 0.3)))
    Condition
      Error:
      ! newdata has a missing value of x2, which had none in the fit

---

    Code
      predict(renamed, nd)
    Condition
      Error:
      ! newdata does not match the fit's terms

# a spline with missing values takes its knots from the observed values (#68)

    Code
      act_fit(form, family = poisson(), data = d[is.na(d$x), ])
    Condition
      Error:
      ! the spline term x has no observed value to place knots

