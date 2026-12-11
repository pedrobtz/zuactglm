| Behaviour | Independent oracle |
| --- | --- |
| Linear, treatment-coded factors and interactions, weighted RHS and Hessian | base R model.matrix and weighted crossprod, plus hand-enumerated C fixture |
| Fixed global blocks, including exact boundaries and empty batches | bytewise identical results across irregular batches and hand-computed cancellation distinguishing block sums from a serial sum |
| Packed workspace is independent of row count for 1,000 levels | allocator call count and requested bytes at two distinct N, per-level hand-computed counts |
| Failure of each allocation | injected failure, defined status, zero live allocations, subsequent success |
| Dense Hessian accessor, diagonal and gradient update | fixed dense matrix, hand-computed updated gradient |
| Budget and checked dimensions | exact byte formula, one below/at/above budget, SIZE_MAX edges, allocator untouched on rejection |
| R boundary rejects malformed shapes/batch vectors/indices/weights | typed errors, unchanged inputs, subsequent independent valid call |
