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

local({
  root <- tempfile("ownership-")
  layout <- output_layout(root)
  on.exit(unlink(root, recursive = TRUE, expand = FALSE))
  reject <- function(genes) {
    error <- tryCatch(check_target_directories(layout, genes), error = identity)
    stopifnot(inherits(error, "error"), grepl("directory", conditionMessage(error)))
  }
  reject(c("Item", "item"))
  reject(c("A+B", "A_B"))
  stopifnot(!dir.exists(root))
  dir <- file.path(layout$tech_report, "item_results")
  dir.create(dir, recursive = TRUE)
  notes <- file.path(dir, "notes.txt")
  writeLines("keep", notes)
  reject("item")
  strategies <- file.path(layout$tech_report, "target_strategies.tsv")
  writeLines(c("gene", "Item"), strategies)
  check_target_directories(layout, "Item")
  reject("item")
  writeLines("Item", file.path(dir, ".target-name"))
  writeLines(c("gene", "Other"), strategies)
  check_target_directories(layout, "Item")
  reject(c("Other", "item"))
  stopifnot(identical(readLines(notes), "keep"))

  # Exercise only missing-output handling with an empty lookup table.
  input <- list(output_dir = root, annotation = data.frame(), annotation_path = "mock")
  missing <- function(name) suppressMessages(design_target(input, "mock", name, "auto"))
  stopifnot(missing("Test")$status == "missing")
  marker <- file.path(layout$tech_report, "test_results", ".target-name")
  stopifnot(identical(readLines(marker), "Test"))
  error <- tryCatch(missing("test"), error = identity)
  stopifnot(inherits(error, "error"), identical(readLines(marker), "Test"))
  stopifnot(missing("Test")$status == "missing")
})

local({
  root <- tempfile("summary-")
  dir <- file.path(root, "TechReport")
  dir.create(dir, recursive = TRUE)
  on.exit(unlink(root, recursive = TRUE, expand = FALSE))
  reason <- "first line\r\n\tsecond \"line\"\nthird\tlast"
  expected <- 'first line second "line" third last'
  rows <- data.frame(gene = c("Item", "Other"), class = "test", output_dir = dir,
                     status = "error", stage = "test", reason = c(reason, NA_character_),
                     wet_lab_dir = NA_character_)
  path <- file.path(dir, "design_summary.tsv")
  write_design_summary(rows, path)
  saved <- read.delim(path, quote = "", comment.char = "")
  stopifnot(identical(dim(saved), dim(rows)), identical(saved$reason, c(expected, NA_character_)),
            identical(rows$reason[1], reason))
  benchmark <- new.env()
  sys.source("benchmark/run_dhole.R", envir = benchmark)
  stopifnot(identical(benchmark$read_benchmark_result(root, "Item", 0L)$reason, expected))
  update_target_report(dir, list(failure_reason = reason))
  stopifnot(identical(readLines(file.path(dir, "report.tsv")), paste0("failure_reason\t", expected)))
})

message("Output file tests passed")
