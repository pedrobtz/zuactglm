# act_tariff() refuses a path whose parent cannot be made (#89)

    Code
      act_tariff(fit, file.path(blocker, "sub", "tariff"))
    Condition
      Error:
      ! cannot create directory <tempdir>/<dir>/a-file/sub

---

    Code
      act_tariff(fit, file.path(locked, "tariff"))
    Condition
      Error:
      ! cannot create a directory in <tempdir>/<dir>/locked

# a term of the wrong type, or a base that is not a level, is refused (#89)

    Code
      act_fit(y ~ t_nominal(x), data = d)
    Condition
      Error:
      ! a nominal term must be a factor or character vector

---

    Code
      act_fit(y ~ t_linear(ch), data = d)
    Condition
      Error:
      ! a linear term is one numeric column

---

    Code
      act_fit(y ~ t_spline(ch), data = d)
    Condition
      Error:
      ! a spline term is one numeric column

---

    Code
      act_fit(y ~ t_nominal(a, base = "z"), data = d)
    Condition
      Error:
      ! base level is not a level of the factor

---

    Code
      act_fit(y ~ t_fused(a, base = "z"), data = d)
    Condition
      Error:
      ! base level is not a level of the factor

---

    Code
      act_fit(y ~ t_nominal(a) + t_linear(two, penalty = "lasso"), data = d, lambda = 1)
    Condition
      Error:
      ! a penalised linear term is constant: two

# a family that is not one, or with a link the engine lacks, is refused (#89)

    Code
      act_fit(y ~ t_linear(x), family = poisson(link = "sqrt"), data = d)
    Condition
      Error:
      ! unsupported link 'sqrt'

# a column that is a factor in some batches only is refused (#89)

    Code
      act_fit(y ~ t_nominal(a), data = src)
    Condition
      Error:
      ! the column a is a factor in some batches and not in others

# knots that do not give df basis columns are refused (#89)

    Code
      act_fit(y ~ t_spline(v, df = 5, knots = c(rep(0, 4), rep(1, 4))), data = d)
    Condition
      Error:
      ! knots must give exactly df B-spline basis columns

# functions given something other than a fit or a data frame refuse it (#89)

    Code
      act_groups(list())
    Condition
      Error:
      ! act_groups() needs an act_fit object

---

    Code
      act_path(list())
    Condition
      Error:
      ! act_path() needs an act_fit object

---

    Code
      act_refit(list())
    Condition
      Error:
      ! act_refit() needs an act_fit object

---

    Code
      predict(fit, as.matrix(d[c("x", "exposure")]))
    Condition
      Error:
      ! newdata must be a data frame

---

    Code
      act_lift(fit, as.list(d))
    Condition
      Error:
      ! data must be a data frame

---

    Code
      act_compare(fit, fit, d[0, ])
    Condition
      Error:
      ! data must be a data frame with rows

---

    Code
      act_refit(bare)
    Condition
      Error:
      ! the fit carries no training data; pass data =

# a start, or a group key, of the wrong length is refused (#89)

    Code
      act_fit(y ~ t_linear(x), data = d, start = c(0, 0, 0))
    Condition
      Error:
      ! start must have one value per coefficient

---

    Code
      act_fit(y ~ t_linear(x, penalty = "lasso"), data = d, lambda = "cv", group = d$
      a[-1])
    Condition
      Error:
      ! group must be one key per row

# predict() refuses an interaction level the fit did not see (#89)

    Code
      predict(fit, nd)
    Condition
      Error:
      ! newdata has a level unseen in the fit

# act_relativities() refuses a term that is neither a name nor an index of a level term (#89)

    Code
      act_relativities(fit, TRUE)
    Condition
      Error:
      ! term must be a term name or a term index

---

    Code
      act_relativities(fit, 1.5)
    Condition
      Error:
      ! term must be a term name or a term index

---

    Code
      act_relativities(fit, 3L)
    Condition
      Error:
      ! term must be a term name or a term index

---

    Code
      act_relativities(fit, 2L)
    Condition
      Error:
      ! act_relativities() is per level of a t_nominal() or t_fused() term

