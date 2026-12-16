## Test environments

The r-actions full profile, run on the pull request and weekly:

* macOS (latest), R release
* Windows (latest), R release and R devel
* Ubuntu (latest), R release and R oldrel-1
* Ubuntu with gcc (latest) and clang (latest), and a clang container
* Ubuntu without the long double type (`nold`)
* Ubuntu with no suggested packages installed (`nosuggests`)
* AddressSanitizer, UndefinedBehaviorSanitizer and valgrind runs of the
  native code (`native-checks`)

## R CMD check results

0 errors | 0 warnings | 1 note

* This is a new submission.

## Notes

`zuarrow` is in `Suggests` and every use of it is conditional. It is not on
CRAN and is listed in `Additional_repositories`.

## Submission

This is the first submission of zuactglm.
