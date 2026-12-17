# Accumulate X'WX and X'Wz over fixed row blocks, in C: the outer IRLS
# step's pass over the rows.
# widths and strides describe the terms (see src/core/zag_accumulate.h), each
# batch is list(terms, weights, working responses), and budget caps the dense
# workspace in bytes (Inf for no cap).
act_accumulate_blocks <- function(
  widths,
  strides,
  batches,
  budget = Inf,
  threads = 1L
) {
  .Call(C_zag_accumulate, widths, strides, batches, budget, as.integer(threads))
}

# The same equations over an encoding's columns, read by the C core in
# consecutive batches of batch_size rows without copying them (#39): equal
# to act_accumulate_blocks() on the same cut to the bit, and so at any batch
# size and thread count (D6, D7).
act_accumulate_rows <- function(
  enc,
  w,
  z,
  batch_size,
  budget = Inf,
  threads = 1L
) {
  .Call(
    C_zag_accumulate_rows,
    enc$widths,
    enc$strides,
    act_cols(enc),
    w,
    z,
    as.integer(batch_size),
    budget,
    as.integer(threads)
  )
}
