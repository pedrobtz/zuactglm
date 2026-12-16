# The PDF manual (#93): pdflatex has no glyph for a Greek letter or a math
# symbol written as UTF-8, so the Rd must spell them as \eqn{} or words.

test_that("the Rd holds no character the PDF manual cannot set (#93)", {
  src <- testthat::test_path("..", "..", "man")
  db <- if (dir.exists(src)) tools::Rd_db(dir = dirname(normalizePath(src))) else
    tools::Rd_db("zuactglm")
  expect_gt(length(db), 0L)
  txt <- vapply(db, function(rd) enc2utf8(paste(as.character(rd), collapse = "")), "")
  # The Greek and Mathematical Operators blocks.
  bad <- grepl("[\\x{0370}-\\x{03ff}\\x{2200}-\\x{22ff}]", txt, perl = TRUE)
  expect_identical(names(txt)[bad], character(0))
})
