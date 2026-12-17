# the max_coef refusal names the largest terms by coefficient count (§4.5, #131)

    Code
      act_fit(y ~ t_nominal(f) + t_spline(x, df = 20) + t_spline(z, df = 8) + t_inter(
        f, g) + t_linear(w), poisson(), data = d, max_coef = 30)
    Condition
      Error:
      ! 36 coefficients exceed max_coef = 30; the largest terms are t_spline(x) (19 coefficients), t_spline(z) (7) and t_inter(f, g) (6)

