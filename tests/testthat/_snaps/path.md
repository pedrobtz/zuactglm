# a Tweedie profile with no finite log-likelihood is refused as such (#69)

    Code
      act_fit(y ~ t_linear(x), act_tweedie(NULL), data = d)
    Condition
      Error:
      ! the Tweedie profile log-likelihood is not finite at any power of the grid

