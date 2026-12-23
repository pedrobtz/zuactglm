# a step to an invalid mean or a non-finite deviance is halved, as glm() halves it (#66)

    Code
      act_fit(y ~ t_linear(x), poisson(link = "identity"), data = d0)
    Condition
      Error:
      ! the IRLS line search found no step with a finite deviance and means in the family's domain

# an unpenalised fit on aliased columns is zuactglm_error_converge

    Code
      act_fit(y ~ t_nominal(a) + t_linear(x) + t_linear(x2), family = poisson(),
      offset = log(exposure), data = d)
    Condition
      Error:
      ! the weighted Hessian is not positive definite

# a column that is zero on every kept row of the fit is refused as data (#66)

    Code
      act_fit(y ~ t_linear(x) + t_linear(z), poisson(), data = d, weights = w)
    Condition
      Error:
      ! the linear term z is zero on every kept row

---

    Code
      act_fit(y ~ t_spline(x, df = 7, knots = kn, penalty = "none"), poisson(), data = d)
    Condition
      Error:
      ! a basis column of the spline term x is zero on every kept row: its knots leave a span with no values

