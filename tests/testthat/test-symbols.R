test_that("the shared library exports only R_init_zuactglm", {
  dll <- getLoadedDLLs()[["zuactglm"]]
  expect_false(is.null(dll))
  path <- shQuote(dll[["path"]])
  windows <- .Platform$OS.type == "windows"
  # On Windows arm64 the objdump on the PATH is the runner's x86_64 GNU
  # binutils, which cannot read an arm64 DLL; Rtools' aarch64 toolchain
  # ships LLVM's readers instead.
  arm64 <- windows && R.version$arch == "aarch64"
  tool <- if (arm64) "llvm-readobj" else if (windows) "objdump" else "nm"
  skip_if_not(nzchar(Sys.which(tool)), paste(tool, "is unavailable"))

  if (arm64) {
    # One "Name: <symbol>" line per entry of the export table.
    lines <- system2(tool, c("--coff-exports", path), stdout = TRUE)
    expect_null(attr(lines, "status"))
    names <- grep("^\\s*Name:", lines, value = TRUE)
    symbols <- sub("^\\s*Name:\\s*", "", names)
  } else if (windows) {
    # A PE symbol table (nm) includes private symbols. The export table is
    # what a DLL consumer can resolve. Both binutils ordinal formats end
    # each entry with its name.
    lines <- system2(tool, c("-p", path), stdout = TRUE)
    expect_null(attr(lines, "status"))
    start <- grep("[Ordinal/Name Pointer] Table", lines, fixed = TRUE)
    expect_length(start, 1L)
    rows <- tail(lines, -start)
    blank <- match("", trimws(rows), nomatch = length(rows) + 1L)
    rows <- head(rows, blank - 1L)
    # Entries carry an ordinal in brackets; the column header does not.
    rows <- rows[grepl("]", rows, fixed = TRUE)]
    symbols <- sub("^.*[[:space:]]", "", trimws(rows))
  } else {
    darwin <- Sys.info()[["sysname"]] == "Darwin"
    flags <- if (darwin) "-gU" else c("-D", "--defined-only")
    lines <- system2(tool, c(flags, path), stdout = TRUE)
    expect_null(attr(lines, "status"))
    symbols <- sub("^.*[[:space:]]", "", trimws(lines))
    if (darwin) {
      symbols <- sub("^_", "", symbols)
    }
    # An instrumented ELF links libgcov or the sanitizer runtimes. Their
    # own exported entry points vary by compiler. Keep the ordinary-build
    # check exact.
    all_symbols <- system2(tool, path, stdout = TRUE)
    expect_null(attr(all_symbols, "status"))
    if (any(grepl("__gcov_|__llvm_profile_|__asan_", all_symbols))) {
      compiler <- grepl("^(__gcov_|__llvm_|__asan_|__start_asan|__stop_asan)", symbols) |
        symbols %in% c("mangle_path", "reset_fn_list", "writeout_fn_list")
      symbols <- symbols[!compiler]
    }
  }
  expect_identical(symbols, "R_init_zuactglm")
})

test_that("R resolves native routines only through their registered symbols", {
  dll <- getLoadedDLLs()[["zuactglm"]]
  expect_false(dll[["dynamicLookup"]])
  routines <- getDLLRegisteredRoutines(dll)$.Call
  expect_true("zag_build_flags" %in% names(routines))
  expect_error(.Call("zag_build_flags", PACKAGE = "zuactglm"), class = "error")
})
