# a fit refuses values outside its own boundary knots (#56)

    Code
      act_fit(y ~ t_spline(x, df = 5, knots = knots), family = poisson(), data = d)
    Condition
      Error:
      ! values of x lie outside its boundary knots 1 and 9

