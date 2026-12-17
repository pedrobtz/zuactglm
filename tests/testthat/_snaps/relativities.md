# relativities are refused unless the link is log, at all three entry points (#104)

    Code
      act_relativities(fits$logit, "f")
    Condition
      Error:
      ! act_relativities() needs a log link, not logit, as a relativity is exp(coefficient) only under it; act_refit() gives the link-scale Wald coefficients, se and vcov

