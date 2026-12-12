#!/usr/bin/env Rscript
source("oligo_designer.R")
source("test/test_output_files.R")
source("test/test_qc_policy.R")
source("test/test_restriction_sites.R")
source("test/test_ncrna.R")

check <- function(value, message) {
  if (!isTRUE(value)) stop(message, call. = FALSE)
}
expect_error <- function(expression, pattern, class = "error") {
  error <- tryCatch({ force(expression); NULL }, error = identity)
  check(inherits(error, class) && grepl(pattern, conditionMessage(error)),
        paste("Expected", class, pattern))
}

# 3, 12: cassette selection depends only on the restriction sites and arc length.
cassette <- strrep("ACGT", 20L)
backbone <- strrep("G", 200L)
plasmid <- paste0("ACTAGT", cassette, "CTGCAG", backbone)
for (sequence in c(plasmid, reverse_complement_string(plasmid),
                   paste0(substr(plasmid, 20L, nchar(plasmid)), substr(plasmid, 1L, 19L)))) {
  pair <- find_oriented_restriction_pair(sequence, "ACTAGT", "CTGCAG")
  check(identical(pair$cassette, cassette), "pTarget selected the wrong cassette arc")
  check(identical(pair$backbone, backbone), "pTarget retained the wrong backbone arc")
}
minimal_pair <- find_oriented_restriction_pair(
  paste0("ACTAGT", strrep("C", 10L), "CTGCAG", strrep("G", 40L)),
  "ACTAGT",
  "CTGCAG"
)
check(identical(minimal_pair$cassette, strrep("C", 10L)),
      "Restriction-site validation unexpectedly imposes a cassette length")
expect_error(
  derive_sgrna_annealing(minimal_pair$cassette),
  "is incompatible with the sgRNA layout"
)
long_arc_pair <- find_oriented_restriction_pair(
  paste0("ACTAGT", strrep("A", 40L), "CTGCAG", strrep("G", 10L)),
  "ACTAGT",
  "CTGCAG",
  "forward"
)
check(identical(long_arc_pair$cassette, strrep("A", 40L)),
      "Explicit cassette arc was ignored")
custom_sites <- inspect_sgrna_ptarget(
  paste0(
    "GGATCC",
    "TGCATGCATGCATGCATGCA",
    SGRNA_SCAFFOLD,
    "CCCGGG",
    "AAGCTT",
    strrep("A", 120L)
  ),
  "GGATCC",
  "AAGCTT"
)
check(
  custom_sites$annealing$original_n20 == "TGCATGCATGCATGCATGCA" &&
    as.character(custom_sites$template$sequence) == SGRNA_SCAFFOLD,
  "A compatible pTarget with custom restriction sites was rejected"
)
check(identical(circular_match_positions("AAAA", "AAA"), 1:4),
      "Overlapping/circular sites were missed")

# Bakta GFF3 files may include an embedded FASTA section after the features.
local({
  path <- tempfile(fileext = ".gff3")
  on.exit(unlink(path))
  writeLines(c(
    "##gff-version 3",
    paste(
      "contig_1", "Bakta", "CDS", 1, 12, ".", "+", 0,
      "ID=cds1;locus_tag=LOC1;gene=test_gene",
      sep = "\t"
    ),
    "##FASTA",
    ">contig_1",
    "ACGTACGTACGT"
  ), path)
  annotation <- read_genome_annotation(path, "gff")
  check(
    nrow(annotation) == 1L &&
      annotation$gene[[1]] == "test_gene" &&
      annotation$locus_tag[[1]] == "LOC1" &&
      annotation$start[[1]] == 1 &&
      annotation$stop[[1]] == 12,
    "Embedded FASTA was not excluded from Bakta GFF3 parsing"
  )
})

# The installed CHOPCHOP interpreter is a PATH command, not a project file.
local({
  directory <- tempfile(); dir.create(directory)
  on.exit(unlink(directory, recursive = TRUE))
  genome <- file.path(directory, "genome.fasta")
  annotation <- file.path(directory, "genome.gff")
  target <- file.path(directory, "target.fasta")
  writeLines(c(">chr", strrep("ACGT", 100)), genome)
  writeLines("chr\ttest\tCDS\t10\t300\t.\t+\t0\tID=cds1;gene=test_gene", annotation)
  compatible_plasmid <- paste0(
    "ACTAGT",
    "ACGTACGTACGTACGTACGT",
    SGRNA_SCAFFOLD,
    "GAATTCTCTAGAGTCGAC",
    "CTGCAG",
    backbone
  )
  writeLines(c(">target", compatible_plasmid), target)
  cli <- parse_designer_args(c(
    "--genome", genome, "--genome-annotation", annotation,
    "--annotation-format", "gff", "--target-plasmid", target,
    "--output-dir", directory, "--cds", "test_gene",
    "--primer3-monovalent-salt-mm", "62.5", "--primer3-divalent-salt-mm", "2.25",
    "--primer3-dntp-mm", "0.75", "--primer3-dna-nm", "37.5"
  ))
  input <- make_design_input(cli)
  check(identical(input$parameters$sgrna_forward_annealing,
                  SGRNA_FORWARD_ANNEALING) &&
          identical(input$parameters$sgrna_reverse_annealing,
                    SGRNA_REVERSE_ANNEALING) &&
          identical(input$parameters$sgrna_scaffold, SGRNA_SCAFFOLD),
        "sgRNA primers were not derived from the supplied pTarget architecture")
  check(identical(input$tools$chopchop_python, "chopchop-python"),
        "Default CHOPCHOP interpreter was replaced with a nonexistent project path")
  custom_python <- file.path(directory, "custom-python")
  cli$chopchop_python <- custom_python
  check(identical(make_design_input(cli)$tools$chopchop_python, custom_python),
        "Explicit CHOPCHOP interpreter path was overridden")
  custom_settings <- sgrna_sequence_settings(paste0("AC", SGRNA_SCAFFOLD), overhang = "ACGTCG")
  cli <- utils::modifyList(cli, c(custom_settings, list(
    bridge_sequence = "ACGTCGATCG", n20_mid_closeness_max = 0,
    n20_arm_min_distance = 17L, cds_fs = TRUE
  )))
  writeLines(c(">target", paste0("ACTAGT", strrep("C", 20L),
    custom_settings$sgrna_scaffold, "CTGCAG", backbone)), target)
  input <- make_design_input(cli)
  keys <- c(names(custom_settings), "bridge_sequence", "n20_mid_closeness_max",
            "n20_arm_min_distance", "cds_fs")
  check(identical(input$parameters[keys], cli[keys]),
        "Custom service sequences or independent constraints were lost in shared settings")
  foreach::registerDoSEQ()
  tech_report <- output_layout(directory)$tech_report
  dir.create(tech_report)
  report_path <- file.path(tech_report, "run_parameters.tsv")
  write_run_parameters(input, data.frame(gene = "test_gene", class = "cds"), report_path)
  report <- read_tsv(report_path, show_col_types = FALSE)
  values <- setNames(report$value, report$parameter)
  expected_buffer <- c(monovalent_salt_mm = 62.5, divalent_salt_mm = 2.25,
                       dntp_mm = 0.75, dna_nm = 37.5)
  check(identical(cli$primer3_buffer, expected_buffer) &&
          identical(input$parameters$primer3_buffer, expected_buffer),
        "CLI buffer overrides did not reach design input")
  for (key in names(expected_buffer)) {
    check(as.numeric(values[[paste0("primer3_buffer_", key)]]) == expected_buffer[[key]],
          paste("Run report lost Primer3 buffer setting", key))
  }
  settings <- file.path(directory, "primer3_settings.txt")
  write_primer3_settings(settings, 400L, 500L, input$parameters$primer3_buffer)
  check(all(c("PRIMER_SALT_MONOVALENT=62.5", "PRIMER_SALT_DIVALENT=2.25",
              "PRIMER_DNTP_CONC=0.75", "PRIMER_DNA_CONC=37.5") %in% readLines(settings)),
        "Primer3 settings lost buffer overrides")
  check(values[["bridge_sequence"]] == cli$bridge_sequence &&
    values[["ptarget_sgrna_scaffold"]] == cli$sgrna_scaffold &&
    values[["ptarget_sgrna_forward_annealing"]] == cli$sgrna_forward_annealing &&
    values[["ptarget_sgrna_reverse_annealing"]] == cli$sgrna_reverse_annealing &&
    values[["sgrna_reverse_overhang"]] == cli$sgrna_reverse_overhang &&
    values[["sgrna_product_overlap"]] == cli$sgrna_product_overlap &&
    values[["n20_mid_closeness_max"]] == "0",
    "Run report lost configured service sequences or midpoint threshold")
})

# 4, 13: separately specified genomic N20 and PAM on both strands.
local({
  path <- tempfile(fileext = ".tsv")
  on.exit(unlink(path))
  target <- "ACGTACGTACGTACGTACGTTGG"
  sequence <- paste0(strrep("A", 49), target, strrep("A", 27),
                     reverse_complement_string(target), strrep("A", 77))
  table <- data.frame(genomic_location = c("chr:50", "chr:100"),
                      target_sequence = target, strand = c("+", "-"),
                      self_complementarity = 0L, mm0 = 0L)
  write_tsv(table, path)
  feature <- list(start = 1L, end = 200L, length = 200L)
  pool <- filter_grnas(path, feature, "ncrna", 0L, DNAString(sequence))
  plus <- pool[pool$strand == "+", ]
  minus <- pool[pool$strand == "-", ]
  check(identical(as.integer(plus[1, c("n20_start", "n20_end", "pam_start", "pam_end")]),
                  c(50L, 69L, 70L, 72L)), "Incorrect plus N20/PAM")
  check(identical(as.integer(minus[1, c("n20_start", "n20_end", "pam_start", "pam_end")]),
                  c(103L, 122L, 100L, 102L)), "Incorrect minus N20/PAM")
  check(all(prepare_grna_pool(pool, 1L, "minus")$strand == "-") &&
          all(prepare_grna_pool(pool, 1L, "plus")$strand == "+") &&
          nrow(prepare_grna_pool(pool, 1L, "both")) == 2L,
        "Single-N20 strand policy was ignored")
  expect_error(filter_grnas(path, feature, "ncrna", 0L, DNAString(strrep("A", 200))),
               "does not match")
})

# 8, 22: missing products remain a QC rejection; oversized products keep coordinates.
local({
  path <- tempfile(fileext = ".fasta")
  on.exit(unlink(path))
  forward <- "ACGTTGCAACGTTCGATCGA"
  reverse <- "TGCACCGATGTTACGTCAGT"
  sequence <- paste0(forward, strrep("A", 100), reverse_complement_string(reverse))
  writeXStringSet(DNAStringSet(c(chr = sequence)), path)
  refs <- make_specificity_references(path, path)
  config <- primer_qc_defaults()
  config$max_mismatches <- 0L
  config$max_product_size <- 80L
  expected <- list(reference_id = "genome::chr", start = 1L, end = 140L, size = 140L)
  cache <- new.env(parent = emptyenv())
  result <- evaluate_pair_specificity(forward, reverse, refs, expected, config, cache)
  check(!result$passed && nrow(result$amplicons) > 0L &&
          all(result$amplicons$invalid_size) && all(is.na(result$amplicons$sequence)),
        "Oversized amplicons lost their trace or materialized sequences")
  cached <- ls(cache)
  again <- evaluate_pair_specificity(forward, reverse, refs, expected, config, cache)
  check(identical(result, again) && identical(ls(cache), cached) && length(cached) == 2L,
        "Binding-site cache changed specificity results")
  missing <- evaluate_pair_specificity(strrep("G", 20), strrep("C", 20), refs,
                                      expected, config)
  trace <- new_primer_qc_trace()
  append_primer_qc_trace(trace, "missing", "pair1", specificity = missing)
  check(!missing$passed && grepl("expected_product_not_found", missing$rejection_reason) &&
          nrow(trace$binding_sites[[1]]) == 0L && nrow(trace$amplicons[[1]]) == 0L,
        "Empty specificity trace is not a normal rejection")
})

# 9: opt == max must still visit an interior deletion for a short CDS.
local({
  directory <- tempfile(); dir.create(directory)
  old_primer3 <- callPrimer3
  old_qc <- evaluate_candidate_reaction
  on.exit({
    assign("callPrimer3", old_primer3, .GlobalEnv)
    assign("evaluate_candidate_reaction", old_qc, .GlobalEnv)
    unlink(directory, recursive = TRUE)
  })
  calls <- 0L
  assign("callPrimer3", function(seq, ...) {
    calls <<- calls + 1L
    data.frame(PRIMER_LEFT_pos = 1L, PRIMER_RIGHT_pos = nchar(seq),
               PRIMER_LEFT_SEQUENCE = substr(seq, 1L, 20L),
               PRIMER_RIGHT_SEQUENCE = reverse_complement_string(substr(seq, nchar(seq)-19L, nchar(seq))))
  }, .GlobalEnv)
  assign("evaluate_candidate_reaction", function(...) stop("reached_valid_geometry"), .GlobalEnv)
  selected <- list(n20_range = c(1130L, 1149L),
                   table = data.frame(target_sequence = "ACGTACGTACGTACGTACGTTGG"))
  input <- list(genome = DNAString(strrep("ACGT", 500)),
                target_plasmid_sequence = DNAString(plasmid),
                tools = list(primer3 = file.path(.dhole_project_dir, "oligo_designer.R"),
                             primer3_config = "unused"),
                parameters = list(left_arm = c(min = 30L, opt = 30L, max = 30L),
                                  right_arm = c(min = 40L, opt = 40L, max = 40L),
                                  n20_arm_min_distance = 40L, cds_fs = FALSE,
                                  bridge_sequence = DEFAULT_BRIDGE_SEQUENCE,
                                  sgrna_product_overlap = SGRNA_PRODUCT_OVERLAP,
                                  threads = 1L, primer3_generation = primer3_generation_defaults(),
      primer3_buffer = primer3_buffer_parameters(), site1 = "ACTAGT", site2 = "CTGCAG",
       sgrna_scaffold = SGRNA_SCAFFOLD, ptarget_cassette_arc = "forward"))
  expect_error(design_homology_arms(input, list(start = 1001L, end = 1300L,
               length = 300L, strand = "+"), selected,
               "cds", directory), "reached_valid_geometry")
  check(calls == 4L, "Short CDS did not reach the second geometry at fixed arm lengths")
  assign("evaluate_candidate_reaction", function(...) list(
    passed = TRUE, rejection_reason = "", risk_warnings = "QC fallback",
    specificity = list(passed = TRUE, n_expected_products = 1,
      n_high_risk_offtarget_products = 0, n_all_offtarget_products = 0,
      n_perfect_3p_offtarget_sites = 0),
    openprimer = list(passed = FALSE, failed_soft_constraints = 1L,
      penalty = 1, max_dimer_risk = 0, abs_tm_diff = 0),
    policy = list(strict_passed = FALSE, blocking_passed = TRUE)
  ), .GlobalEnv)
  input$parameters$filtering_level <- 1L
  calls <- 0L
  lite <- design_homology_arms(input, list(start = 1001L, end = 1300L,
    length = 300L, strand = "+"), selected, "cds", directory)
  check(!is.null(lite) && calls == 4L,
        "Lite must return the first structurally valid fallback without more attempts")
  input$parameters$filtering_level <- 2L
  calls <- 0L
  default <- design_homology_arms(input, list(start = 1001L, end = 1300L,
    length = 300L, strand = "+"), selected, "cds", directory)
  check(!is.null(default) && calls > 4L, "Default must continue searching after fallback")
  assign("callPrimer3", function(...) data.frame(), .GlobalEnv)
  check(is.null(design_homology_arms(input, list(start = 1001L, end = 1300L,
             length = 300L, strand = "+"), selected,
             "cds", directory)), "Zero Primer3 candidates broke the homology search")

  # Multiple N20s must not stop the search before trimmed products become available.
  input$parameters$left_arm <- c(min = 30L, opt = 60L, max = 60L)
  input$parameters$right_arm <- c(min = 40L, opt = 70L, max = 70L)
  assign("callPrimer3", function(seq, ...) {
    calls <<- calls + 1L
    if (calls <= 40L) return(data.frame())
    data.frame(
      PRIMER_LEFT_pos = 11L, PRIMER_RIGHT_pos = nchar(seq) - 10L,
      PRIMER_LEFT_SEQUENCE = substr(seq, 11L, 30L),
      PRIMER_RIGHT_SEQUENCE = reverse_complement_string(
        substr(seq, nchar(seq) - 29L, nchar(seq) - 10L))
    )
  }, .GlobalEnv)
  assign("evaluate_candidate_reaction", function(...) stop("reached_valid_geometry"), .GlobalEnv)
  for (strand in c("+", "-")) {
    feature <- list(start = 1001L, end = 1300L, length = 300L, strand = strand)
    for (starts in list(c(1060L, 1221L), c(1060L, 1140L, 1221L))) {
      selected <- list(
        n20_range = range(c(starts, starts + 19L)),
        table = data.frame(
          target_sequence = rep("ACGTACGTACGTACGTACGTTGG", length(starts)),
          n20_start = starts, n20_end = starts + 19L)
      )
      calls <- 0L
      # At attempt 21 the template gap is 1021..1280, but products bound
      # a deletion of 1011..1290, leaving >= 40 nt to both outer N20s.
      expect_error(design_homology_arms(input, feature, selected, "cds", directory),
                   "reached_valid_geometry")
    }
    selected$n20_range <- c(1040L, 1260L)
    selected$table$n20_start <- c(1040L, 1140L, 1241L)
    selected$table$n20_end <- selected$table$n20_start + 19L
    calls <- 0L
    check(is.null(design_homology_arms(input, feature, selected, "cds", directory)),
          "Extending the search must not admit products less than 40 nt from an N20")
    check(calls > 40L && calls <= 600L,
          "Unsuccessful multi-N20 search did not terminate within the CDS")
  }
})

# 11: an expected product plus a shorter product is not unique.
local({
  forward <- "ACGTTGCAACGTTCGATCGA"
  reverse <- "TGCACCGATGTTACGTCAGT"
  template <- paste0(forward, strrep("A", 40), reverse_complement_string(reverse),
                      strrep("A", 40), reverse_complement_string(reverse))
  expect_error(simulate_full_primer_pcr("multiple", "test", "synthetic", template,
               "F", "R", forward, reverse, forward, reverse, 45), "unambiguous PCR")
})

# 16: indexes follow FASTA content, Bowtie version, completeness, and success.
local({
  directory <- tempfile(); dir.create(directory)
  fasta <- file.path(directory, "genome.fasta")
  writeLines(c(">chr", "ACGT"), fasta)
  old_run <- run_tool
  calls <- 0L
  fail_build <- FALSE
  assign("run_tool", function(command, args, ...) {
    calls <<- calls + 1L
    if (command == "faToTwoBit") writeLines("index", args[[2]]) else {
      if (fail_build) stop("interrupted index")
      for (suffix in c(".1.ebwt", ".2.ebwt", ".3.ebwt", ".4.ebwt", ".rev.1.ebwt", ".rev.2.ebwt")) {
        writeLines("index", paste0(args[[2]], suffix))
      }
    }
  }, .GlobalEnv)
  on.exit({ assign("run_tool", old_run, .GlobalEnv); unlink(directory, recursive = TRUE) })
  input <- list(genome_path = fasta, output_dir = directory)
  assets <- prepare_chopchop_assets(input)
  prepare_chopchop_assets(input)
  check(calls == 2L, "Matching indexes were rebuilt")
  writeLines(
    c(unname(tools::md5sum(fasta)), "bowtie=1.2.3"),
    file.path(assets$directory, "genome.fasta.md5")
  )
  prepare_chopchop_assets(input)
  check(calls == 4L, "Indexes from an older Bowtie version were reused")
  writeLines(c(">chr", "TGCA"), fasta)
  prepare_chopchop_assets(input)
  check(calls == 6L, "Changed FASTA reused stale indexes")
  unlink(file.path(assets$directory, "genome.rev.2.ebwt"))
  fail_build <- TRUE
  expect_error(prepare_chopchop_assets(input), "interrupted index")
  check(!file.exists(file.path(assets$directory, "genome.fasta.md5")),
        "Failed indexing left a success marker")
  fail_build <- FALSE
  prepare_chopchop_assets(input)
  check(calls == 10L, "Incomplete indexing was not retried")
})

# 17: importing in another working directory changes no global cwd.
local({
  previous <- getwd()
  on.exit(setwd(previous))
  setwd(tempdir())
  imported <- new.env(parent = .GlobalEnv)
  source(file.path(.dhole_project_dir, "oligo_designer.R"), local = imported)
  check(identical(getwd(), tempdir()) && is.function(imported$callPrimer3) &&
          identical(imported$.dhole_project_dir, .dhole_project_dir),
        "Absolute import depends on cwd or changes it")
})

# 19: distinguish no candidates, PRIMER_ERROR and a nonzero process exit.
local({
  directory <- tempfile("primer3 paths with spaces "); dir.create(directory)
  on.exit(unlink(directory, recursive = TRUE))
  executable <- file.path(directory, "fake primer3")
  input_file <- file.path(directory, "input file")
  output_file <- file.path(directory, "output file")
  report <- file.path(directory, "report file")
  make_tool <- function(body) {
    writeLines(c("#!/bin/sh",
      'if [ "$1" = "--about" ]; then echo "primer3 release 2.6.1"; exit 0; fi',
      'for arg do case "$arg" in --output=*) output=${arg#--output=} ;; esac; done',
      body), executable)
    Sys.chmod(executable, "0755")
  }
  run <- function() callPrimer3(strrep("ACGT", 100), name = "test", primer3 = executable,
    settings = file.path(directory, "settings file"), thermo.param = directory,
    p3_input_file = input_file, p3_output_file = output_file, report = report)
  make_tool('printf "PRIMER_PAIR_NUM_RETURNED=0\\n=\\n" > "$output"')
  check(is.data.frame(run()), "Zero Primer3 candidates are not a normal result")
  check(!file.exists(input_file) && !file.exists(output_file), "No-candidate temp files leaked")
  make_tool('printf "PRIMER_ERROR=broken setting\\n=\\n" > "$output"')
  expect_error(run(), "broken setting", "primer3_error")
  check(!file.exists(input_file) && !file.exists(output_file), "PRIMER_ERROR temp files leaked")
  make_tool('echo "failed deliberately" >&2; exit 7')
  expect_error(run(), "exit status 7.*failed deliberately", "primer3_error")
  check(!file.exists(input_file) && !file.exists(output_file) &&
          grepl("failed deliberately", paste(readLines(paste0(report, ".stderr.log")), collapse = "")),
        "Process failure lost stderr or leaked temp files")
})

# 22: preserve IUPAC meaning and the agreed optional frame policy.
check(identical(reverse_complement_string("ARYKMBDHVN"), "NBDHVKMRYT"), "Incorrect IUPAC RC")
check(identical(vapply(198:200, function(n) design_bridge("cds", n), character(1)),
                c("ATGACTGCCCGCAAG", "ATGACTGCCCGCA", "ATGACTGCCCGCAA")),
      "CDS bridge does not compensate deletion phase")
message("Targeted regressions passed")
