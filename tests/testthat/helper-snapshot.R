# A snapshot transform for messages that name a path (#118): the session's
# temporary directory, however spelled, becomes <tempdir>, and the
# directory withr::local_tempdir() makes in it <tempdir>/<dir>, with
# forward slashes, so a snapshot reads the same on every OS and run.
scrub_tempdir <- function(lines) {
  lines <- gsub("\\", "/", lines, fixed = TRUE)
  t <- tempdir()
  dirs <- unique(c(normalizePath(t, "/", mustWork = FALSE), gsub("\\", "/", t, fixed = TRUE)))
  for (d in dirs[order(-nchar(dirs))]) lines <- gsub(d, "<tempdir>", lines, fixed = TRUE)
  gsub("<tempdir>/file[0-9a-f]+", "<tempdir>/<dir>", lines)
}
