## Submission

This is a first submission.

## Test environments

The r-actions full profile, run on the pull request and weekly:

* macOS (latest), R release
* Windows (latest), R release and R devel
* Ubuntu (latest), R release and R oldrel-1
* R-hub r-devel containers `clang23`, `ubuntu-clang` and `ubuntu-gcc16`
* Ubuntu without the long double type (`nold`)
* Ubuntu with no suggested packages installed (`nosuggests`)
* AddressSanitizer, UndefinedBehaviorSanitizer and valgrind runs of the
  native code (`native-checks`)

## R CMD check results

0 errors | 0 warnings | 1 note

* This is a new submission.

## Notes

`zuarrow` is in `Suggests` and every use of it is conditional, so the
package checks without it. It is not on CRAN yet and is listed in
`Additional_repositories`. `zujson` is on CRAN.
