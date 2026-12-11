# Accumulate X'WX and X'Wz over fixed row blocks, in C. Internal engine entry
# point for the outer IRLS step; the public interface arrives with act_fit().
# widths and strides describe the terms (see src/core/zag_accumulate.h), each
# batch is list(terms, weights, working responses), and budget caps the dense
# workspace in bytes (Inf for no cap).
accumulate_blocks <- function(widths, strides, batches, budget = Inf, threads = 1L) {
  .Call(C_zag_accumulate, widths, strides, batches, budget, as.integer(threads))
}
