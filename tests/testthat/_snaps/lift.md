# an offset or weights of the wrong length is refused, never recycled (#73)

    Code
      act_lift(fit, holdout, g = 5L)
    Condition
      Error:
      ! offset must be numeric, one per row

---

    Code
      act_gini(fit, holdout)
    Condition
      Error:
      ! offset must be numeric, one per row

---

    Code
      act_compare(fit, fit, holdout)
    Condition
      Error:
      ! offset must be numeric, one per row

---

    Code
      act_refit(fit, data = holdout)
    Condition
      Error:
      ! offset must be numeric, one per row

---

    Code
      act_refit(fit_w, data = holdout)
    Condition
      Error:
      ! weights must be finite and non-negative, one per row; a row of weight 0 is dropped

---

    Code
      act_gini(fit_c, d)
    Condition
      Error:
      ! offset must be numeric, one per row

---

    Code
      act_refit(fit_c, data = d)
    Condition
      Error:
      ! offset must be numeric, one per row

