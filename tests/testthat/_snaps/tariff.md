# a directory that is not a previous tariff is refused and left untouched (#80)

    Code
      act_tariff(f$fit, other)
    Condition
      Error:
      ! directory <tempdir>/<dir>/other is not empty and not a tariff; act_tariff() replaces only a previous tariff, so give a new or empty directory

---

    Code
      act_tariff(f$fit, mixed)
    Condition
      Error:
      ! directory <tempdir>/<dir>/mixed is not empty and not a tariff; act_tariff() replaces only a previous tariff, so give a new or empty directory

---

    Code
      act_tariff(f$fit, foreign)
    Condition
      Error:
      ! directory <tempdir>/<dir>/foreign is not empty and not a tariff; act_tariff() replaces only a previous tariff, so give a new or empty directory

# a write failure part-way leaves the earlier export intact (#80)

    Code
      act_tariff(fit2, out)
    Condition
      Error:
      ! cannot write the tariff: disk full

---

    Code
      act_tariff(fit2, fresh)
    Condition
      Error:
      ! cannot write the tariff: disk full

