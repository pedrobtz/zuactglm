# zag_accumulate refuses malformed thread counts, budgets and layouts

    Code
      acc(1000000L, 0L, budget = 80)
    Condition
      Error:
      ! the dense workspace for 1000000 columns and 1 threads needs more than the 80-byte budget

---

    Code
      acc(1000001L, 0L, budget = 80)
    Condition
      Error:
      ! the model has too many columns

---

    Code
      acc(999999L, 0L, budget = 80)
    Condition
      Error:
      ! the dense workspace for 999999 columns and 1 threads needs more than the 80-byte budget

