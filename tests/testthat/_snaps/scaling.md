# scale must be TRUE or FALSE (#85)

    Code
      act_fit(y ~ t_linear(x1, penalty = "lasso"), poisson(), data = d, lambda = 1,
      scale = bad)
    Condition
      Error:
      ! scale must be TRUE or FALSE

---

    Code
      act_fit(y ~ t_linear(x1, penalty = "lasso"), poisson(), data = d, lambda = 1,
      scale = bad)
    Condition
      Error:
      ! scale must be TRUE or FALSE

---

    Code
      act_fit(y ~ t_linear(x1, penalty = "lasso"), poisson(), data = d, lambda = 1,
      scale = bad)
    Condition
      Error:
      ! scale must be TRUE or FALSE

---

    Code
      act_fit(y ~ t_linear(x1, penalty = "lasso"), poisson(), data = d, lambda = 1,
      scale = bad)
    Condition
      Error:
      ! scale must be TRUE or FALSE

---

    Code
      act_fit(y ~ t_linear(x1, penalty = "lasso"), poisson(), data = d, lambda = 1,
      scale = bad)
    Condition
      Error:
      ! scale must be TRUE or FALSE

---

    Code
      act_fit(y ~ t_linear(x1, penalty = "lasso"), poisson(), data = d, lambda = 1,
      scale = bad)
    Condition
      Error:
      ! scale must be TRUE or FALSE

---

    Code
      act_fit(y ~ t_linear(x1, penalty = "lasso"), poisson(), data = d, lambda = 1,
      scale = bad)
    Condition
      Error:
      ! scale must be TRUE or FALSE

---

    Code
      act_fit(y ~ t_linear(x1, penalty = "lasso"), poisson(), data = d, lambda = 1,
      scale = bad)
    Condition
      Error:
      ! scale must be TRUE or FALSE

---

    Code
      act_fit(y ~ t_linear(x1, penalty = "lasso"), poisson(), data = d, lambda = 1,
      scale = bad)
    Condition
      Error:
      ! scale must be TRUE or FALSE

# matrix data is refused with a pointer to as.data.frame() (#85)

    Code
      act_fit(y ~ t_linear(x1), poisson(), data = m)
    Condition
      Error:
      ! data must be a data frame or a function returning a data frame or a list of batches, called once per read; use as.data.frame() for a matrix

