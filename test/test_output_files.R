#!/usr/bin/env Rscript
source("oligo_designer.R")

local({
  root <- tempfile("output-files-")
  dir.create(root)
  on.exit(unlink(root, recursive = TRUE, expand = FALSE))
  for (literal in c("r[1]", "r?", "r*")) {
    dirs <- file.path(root, c(literal, "r1"), "item_results")
    for (path in dirs) {
      dir.create(path, recursive = TRUE, showWarnings = FALSE)
      writeLines("original", file.path(path, "notes.txt"))
    }
    files <- file.path(dirs, "notes.txt")
    remove_output_paths(files[1])
    stopifnot(!file.exists(files[1]), identical(readLines(files[2]), "original"))
    remove_output_paths(dirs[1], recursive = TRUE)
    stopifnot(!dir.exists(dirs[1]), file.exists(files[2]))
  }
  # A directory in place of a regular output must cause an explicit failure.
  error <- tryCatch(remove_output_paths(dirs[2]), error = identity)
  stopifnot(inherits(error, "error"), file.exists(files[2]))
})

message("Output file tests passed")
