# act_fit()'s integer controls are whole numbers, straddled at their limits (#82)

    Code
      fit_with(lambda = "cv", group = g, k = .Machine$integer.max, nlambda = 3)
    Condition
      Error:
      ! k = 2147483647 cross-validation folds leave a fold with no rows: the group key has 58 kept groups; use a smaller k

# the max_coef refusal names the largest terms by coefficient count (§4.5, #131)

    Code
      act_fit(y ~ t_nominal(f) + t_spline(x, df = 20) + t_spline(z, df = 8) + t_inter(
        f, g) + t_linear(w), poisson(), data = d, max_coef = 30)
    Condition
      Error:
      ! 36 coefficients exceed max_coef = 30; the largest terms are t_spline(x) (19 coefficients), t_spline(z) (7) and t_inter(f, g) (6)

