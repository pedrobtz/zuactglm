# a cross-validation fold with no kept rows is refused (#70)

    Code
      act_fit(form, poisson(), data = d, lambda = "cv", group = id, k = 10L, nlambda = 5L)
    Condition
      Error:
      ! k = 10 cross-validation folds leave a fold with no rows: the group key has 6 kept groups; use a smaller k

---

    Code
      call()
    Condition
      Error:
      ! cross-validation fold 2 of k = 3 has no rows: the group key has too few kept groups for 3 folds; use a smaller k

---

    Code
      call()
    Condition
      Error:
      ! cross-validation folds 1, 2, 3 of k = 5 have no rows: the group key has too few kept groups for 5 folds; use a smaller k

---

    Code
      call()
    Condition
      Error:
      ! cross-validation folds 2, 5 of k = 6 have no rows: the group key has too few kept groups for 6 folds; use a smaller k

---

    Code
      call()
    Condition
      Error:
      ! k = 7 cross-validation folds leave a fold with no rows: the group key has 6 kept groups; use a smaller k

---

    Code
      call()
    Condition
      Error:
      ! k = 8 cross-validation folds leave a fold with no rows: the group key has 6 kept groups; use a smaller k

---

    Code
      act_fit(form, poisson(), data = d, weights = w, lambda = "cv", group = id, k = 2L,
      nlambda = 5L)
    Condition
      Error:
      ! cross-validation fold 1 of k = 2 has no rows: the group key has too few kept groups for 2 folds; use a smaller k

