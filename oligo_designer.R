#!/usr/bin/env Rscript
# Batch oligo designer. Functions in this file can also be imported by Shiny.

suppressPackageStartupMessages(library(Biostrings))
suppressPackageStartupMessages(library(dplyr))
suppressPackageStartupMessages(library(readr))
suppressPackageStartupMessages(library(argparser))

.dhole_project_dir <- local({
  source_files <- Filter(
    Negate(is.null),
    lapply(sys.frames(), function(x) x$ofile)
  )
  script <- if (length(source_files)) {
    tail(source_files, 1L)[[1]]
  } else {
    path <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[[1]])
    # Rscript may encode spaces in --file. Paths supplied by source() are literal.
    gsub("~+~", " ", path, fixed = TRUE)
  }
  dirname(normalizePath(script, mustWork = TRUE))
})
source(file.path(.dhole_project_dir, "callPrimer3.R"), local = TRUE)

`%||%` <- function(x, y) {
  if (is.null(x)) y else x
}

normalize_restriction_site <- function(site, argument_name) {
  site <- toupper(trimws(as.character(site)))
  if (
    length(site) != 1L ||
      is.na(site) ||
      !nzchar(site) ||
      !grepl("^[ACGT]+$", site)
  ) {
    stop(
      sprintf("%s must be a non-empty A/C/G/T sequence", argument_name),
      call. = FALSE
    )
  }
  site
}

reverse_complement_string <- function(sequence) {
  as.character(reverseComplement(DNAString(toupper(sequence))))
}

SGRNA_GUIDE_LENGTH <- 20L
SGRNA_SCAFFOLD <- paste0(
  "GTTTTAGAGCTAGAAATAGCAAGTTAAAATAAGGCT",
  "AGTCCGTTATCAACTTGAAAAAGT",
  "GGCACCGAGTCGGTGCTTTTTTT"
)
# Default scaffold-end binding arms retained from old_scheme.
SGRNA_FORWARD_ANNEALING <- substr(SGRNA_SCAFFOLD, 1L, 36L)
SGRNA_REVERSE_ANNEALING <- reverse_complement_string(substr(
  SGRNA_SCAFFOLD,
  nchar(SGRNA_SCAFFOLD) - 23L + 1L,
  nchar(SGRNA_SCAFFOLD)
))
SGRNA_REVERSE_OVERHANG <- "AGTTGACGCT"
SGRNA_PRODUCT_OVERLAP <- reverse_complement_string(SGRNA_REVERSE_OVERHANG)
BOWTIE_INDEX_VERSION <- "1.3.1"
DEFAULT_BRIDGE_SEQUENCE <- "ATGACTGCCCGCAAG"

design_bridge <- function(
  design_class,
  deleted_nt,
  bridge_sequence = DEFAULT_BRIDGE_SEQUENCE
) {
  trim <- if (design_class == "cds") {
    (nchar(bridge_sequence) - deleted_nt) %% 3L
  } else {
    0L
  }
  substr(bridge_sequence, 1L, nchar(bridge_sequence) - trim)
}

homology_primer_pair <- function(
  primer_row,
  side,
  bridge,
  site2,
  sgrna_product_overlap = SGRNA_PRODUCT_OVERLAP
) {
  c(
    paste0(
      if (side == "left") sgrna_product_overlap else bridge,
      primer_row$PRIMER_LEFT_SEQUENCE[[1]]
    ),
    paste0(
      if (side == "left") {
        reverse_complement_string(bridge)
      } else {
        paste0("ACG", reverse_complement_string(site2))
      },
      primer_row$PRIMER_RIGHT_SEQUENCE[[1]]
    )
  )
}

circular_match_positions <- function(sequence, motif) {
  sequence <- toupper(as.character(sequence))
  motif <- toupper(as.character(motif))
  sequence_length <- nchar(sequence)
  motif_length <- nchar(motif)
  if (!sequence_length || !motif_length || motif_length > sequence_length) {
    return(integer())
  }
  extended <- paste0(
    sequence,
    if (motif_length > 1L) substr(sequence, 1L, motif_length - 1L) else ""
  )
  hits <- start(matchPattern(
    DNAString(motif),
    DNAString(extended),
    fixed = TRUE
  ))
  as.integer(unique(hits[hits > 0L & hits <= sequence_length]))
}

restriction_site_positions <- function(sequence, site, circular = FALSE) {
  sequence <- toupper(as.character(sequence))
  motifs <- unique(c(site, reverse_complement_string(site)))
  sort(unique(as.integer(unlist(lapply(motifs, function(motif) {
    if (circular) {
      circular_match_positions(sequence, motif)
    } else {
      start(matchPattern(DNAString(motif), DNAString(sequence), fixed = TRUE))
    }
  })))))
}

check_restriction_sites <- function(
  sequence,
  sites,
  context,
  allowed = rep(list(integer()), length(sites)),
  circular = FALSE,
  offset = 0L
) {
  for (i in seq_along(sites)) {
    extra <- setdiff(
      restriction_site_positions(sequence, sites[[i]], circular),
      allowed[[i]]
    )
    if (length(extra)) {
      stop(structure(
        list(
          message = sprintf(
            "unexpected_restriction_site:%s:%s:positions=%s",
            context,
            sites[[i]],
            paste(extra + offset, collapse = ",")
          ),
          call = NULL
        ),
        class = c("restriction_site_error", "error", "condition")
      ))
    }
  }
  invisible(NULL)
}

check_genome_edit_restriction_sites <- function(
  genome,
  left_end,
  right_start,
  bridge,
  sites
) {
  # Retain unchanged sequence at the replacement edges before checking new sites.
  while (
    nchar(bridge) &&
      left_end + 1L < right_start &&
      as.character(genome[left_end + 1L]) == substr(bridge, 1L, 1L)
  ) {
    left_end <- left_end + 1L
    bridge <- substring(bridge, 2L)
  }
  while (
    nchar(bridge) &&
      left_end + 1L < right_start &&
      as.character(genome[right_start - 1L]) ==
        substr(bridge, nchar(bridge), nchar(bridge))
  ) {
    right_start <- right_start - 1L
    bridge <- substr(bridge, 1L, nchar(bridge) - 1L)
  }
  if (!nchar(bridge) && left_end + 1L == right_start) {
    return(invisible(NULL))
  }
  flank <- max(nchar(sites)) - 1L
  left_length <- min(flank, left_end)
  right_length <- min(flank, length(genome) - right_start + 1L)
  sequence <- paste0(
    as.character(subseq(
      genome,
      start = left_end - left_length + 1L,
      width = left_length
    )),
    bridge,
    as.character(subseq(genome, start = right_start, width = right_length))
  )
  allowed <- lapply(sites, function(site) {
    positions <- restriction_site_positions(sequence, site)
    positions[
      positions + nchar(site) - 1L <= left_length |
        positions > left_length + nchar(bridge)
    ]
  })
  check_restriction_sites(
    sequence,
    sites,
    "edited_genome",
    allowed,
    offset = left_end - left_length
  )
}

find_oriented_restriction_pair <- function(
  plasmid,
  site1,
  site2,
  cassette_arc = "shortest"
) {
  sequence <- toupper(as.character(plasmid))
  site1 <- normalize_restriction_site(site1, "site1")
  site2 <- normalize_restriction_site(site2, "site2")
  cassette_arc <- tolower(trimws(as.character(cassette_arc)))
  if (
    length(cassette_arc) != 1L ||
      is.na(cassette_arc) ||
      !cassette_arc %in% c("shortest", "forward", "reverse")
  ) {
    stop("cassette_arc must be shortest, forward or reverse", call. = FALSE)
  }
  if (site1 == site2) {
    stop("site1 and site2 must be different", call. = FALSE)
  }

  locate_site <- function(site, label) {
    forward <- circular_match_positions(sequence, site)
    reverse <- circular_match_positions(
      sequence,
      reverse_complement_string(site)
    )
    positions <- sort(unique(c(forward, reverse)))
    if (length(positions) != 1L) {
      stop(
        sprintf(
          "%s must occur in circular pTarget exactly once; found: %d",
          label,
          length(positions)
        ),
        call. = FALSE
      )
    }
    list(
      position = positions[[1]],
      strands = c(
        if (positions[[1]] %in% forward) "+",
        if (positions[[1]] %in% reverse) "-"
      )
    )
  }

  first <- locate_site(site1, "site1")
  second <- locate_site(site2, "site2")
  possible_orientations <- intersect(first$strands, second$strands)
  if (!length(possible_orientations)) {
    stop("site1 and site2 have incompatible orientations", call. = FALSE)
  }
  make_candidate <- function(orientation) {
    oriented <- if (orientation == "+") {
      sequence
    } else {
      reverse_complement_string(sequence)
    }
    site1_start <- circular_match_positions(oriented, site1)
    site2_start <- circular_match_positions(oriented, site2)
    if (length(site1_start) != 1L || length(site2_start) != 1L) {
      return(NULL)
    }
    rotated <- paste0(
      substr(oriented, site1_start, nchar(oriented)),
      if (site1_start > 1L) substr(oriented, 1L, site1_start - 1L) else ""
    )
    site2_rotated <- ((site2_start - site1_start) %% nchar(oriented)) + 1L
    replaced_length <- site2_rotated + nchar(site2) - 1L
    cassette_start <- nchar(site1) + 1L
    cassette_end <- site2_rotated - 1L
    if (cassette_start > cassette_end || replaced_length >= nchar(oriented)) {
      return(NULL)
    }
    list(
      backbone = substr(rotated, replaced_length + 1L, nchar(rotated)),
      cassette = substr(rotated, cassette_start, cassette_end),
      cassette_length = as.integer(cassette_end - cassette_start + 1L),
      orientation = orientation,
      site1_start = first$position,
      site2_start = second$position
    )
  }

  candidates <- Filter(
    Negate(is.null),
    lapply(possible_orientations, make_candidate)
  )
  if (!length(candidates)) {
    stop(
      "Restriction sites overlap or leave no pTarget backbone",
      call. = FALSE
    )
  }
  if (cassette_arc != "shortest") {
    requested <- if (cassette_arc == "forward") "+" else "-"
    candidates <- Filter(function(x) x$orientation == requested, candidates)
    if (length(candidates) != 1L) {
      stop(
        sprintf(
          "No oriented site pair found for cassette_arc=%s",
          cassette_arc
        ),
        call. = FALSE
      )
    }
    return(candidates[[1]])
  }
  lengths <- vapply(candidates, function(x) x$cassette_length, numeric(1))
  if (sum(lengths == min(lengths)) != 1L) {
    stop(
      "Arcs between site1 and site2 are equal; set cassette_arc=forward or reverse",
      call. = FALSE
    )
  }
  candidates[[which.min(lengths)]]
}

sgrna_sequence_settings <- function(
  scaffold = SGRNA_SCAFFOLD,
  forward = NULL,
  reverse = NULL,
  overhang = SGRNA_REVERSE_OVERHANG
) {
  scaffold <- normalize_restriction_site(scaffold, "--sgrna-scaffold")
  derive_arm <- function(sequence, size, argument, reverse = FALSE) {
    if (is.null(sequence)) {
      if (nchar(scaffold) < size) {
        stop(
          sprintf(
            "Scaffold is shorter than %d nt; set %s explicitly",
            size,
            argument
          ),
          call. = FALSE
        )
      }
      sequence <- if (reverse) {
        reverse_complement_string(substr(
          scaffold,
          nchar(scaffold) - size + 1L,
          nchar(scaffold)
        ))
      } else {
        substr(scaffold, 1L, size)
      }
    }
    normalize_restriction_site(sequence, argument)
  }
  overhang <- normalize_restriction_site(overhang, "--sgrna-reverse-overhang")
  list(
    sgrna_scaffold = scaffold,
    sgrna_forward_annealing = derive_arm(
      forward,
      36L,
      "--sgrna-forward-annealing"
    ),
    sgrna_reverse_annealing = derive_arm(
      reverse,
      23L,
      "--sgrna-reverse-annealing",
      TRUE
    ),
    sgrna_reverse_overhang = overhang,
    sgrna_product_overlap = reverse_complement_string(overhang)
  )
}

derive_sgrna_annealing <- function(
  cassette,
  parameters = sgrna_sequence_settings()
) {
  cassette <- toupper(as.character(cassette))
  if (
    length(cassette) != 1L || !nzchar(cassette) || !grepl("^[ACGT]+$", cassette)
  ) {
    stop("The pTarget cassette must contain only A/C/G/T", call. = FALSE)
  }
  scaffold_start <- SGRNA_GUIDE_LENGTH + 1L
  scaffold_end <- SGRNA_GUIDE_LENGTH + nchar(parameters$sgrna_scaffold)
  if (
    nchar(cassette) < scaffold_end ||
      substr(cassette, scaffold_start, scaffold_end) !=
        parameters$sgrna_scaffold
  ) {
    stop(
      paste(
        "pTarget is incompatible with the sgRNA layout:",
        "N20 and the selected --sgrna-scaffold are expected immediately after site1"
      ),
      call. = FALSE
    )
  }
  list(
    original_n20 = substr(cassette, 1L, SGRNA_GUIDE_LENGTH),
    scaffold = parameters$sgrna_scaffold,
    forward = parameters$sgrna_forward_annealing,
    reverse = parameters$sgrna_reverse_annealing
  )
}

locate_circular_pcr_template <- function(
  plasmid,
  forward_annealing,
  reverse_annealing,
  max_product_size
) {
  sequence <- toupper(as.character(plasmid))
  forward_annealing <- toupper(as.character(forward_annealing))
  reverse_binding <- reverse_complement_string(reverse_annealing)
  sequence_length <- nchar(sequence)
  candidates <- list()
  for (strand in c("+", "-")) {
    oriented <- if (strand == "+") {
      sequence
    } else {
      reverse_complement_string(sequence)
    }
    forward_starts <- circular_match_positions(oriented, forward_annealing)
    reverse_starts <- circular_match_positions(oriented, reverse_binding)
    for (forward_start in forward_starts) {
      for (reverse_start in reverse_starts) {
        offset <- (reverse_start - forward_start) %% sequence_length
        product_length <- offset + nchar(reverse_binding)
        if (
          offset < nchar(forward_annealing) ||
            product_length > max_product_size ||
            product_length > sequence_length
        ) {
          next
        }
        oriented_end <- ((forward_start + product_length - 2L) %%
          sequence_length) +
          1L
        candidates[[length(candidates) + 1L]] <- list(
          sequence = DNAString(substr(
            paste0(oriented, oriented),
            forward_start,
            forward_start + product_length - 1L
          )),
          start = if (strand == "+") {
            forward_start
          } else {
            sequence_length - forward_start + 1L
          },
          end = if (strand == "+") {
            oriented_end
          } else {
            sequence_length - oriented_end + 1L
          },
          strand = strand,
          wraps_origin = oriented_end < forward_start
        )
      }
    }
  }
  if (length(candidates) != 1L) {
    stop(
      sprintf(
        paste(
          "Expected one sgRNA PCR product on circular pTarget;",
          "found: %d"
        ),
        length(candidates)
      ),
      call. = FALSE
    )
  }
  candidates[[1]]
}

inspect_sgrna_ptarget <- function(
  plasmid,
  site1,
  site2,
  cassette_arc = "shortest",
  max_product_size = nchar(as.character(plasmid)),
  parameters = sgrna_sequence_settings()
) {
  pair <- find_oriented_restriction_pair(plasmid, site1, site2, cassette_arc)
  annealing <- derive_sgrna_annealing(pair$cassette, parameters)
  template <- locate_circular_pcr_template(
    plasmid,
    annealing$forward,
    annealing$reverse,
    max_product_size
  )
  if (
    template$strand != pair$orientation ||
      as.character(template$sequence) != annealing$scaffold
  ) {
    stop(
      paste(
        "pTarget is incompatible with the sgRNA layout:",
        "Annealing regions do not flank the selected --sgrna-scaffold"
      ),
      call. = FALSE
    )
  }
  list(pair = pair, annealing = annealing, template = template)
}

model_edited_ptargets <- function(
  plasmid,
  sgrna_products,
  left_arm_product,
  bridge,
  right_arm_product,
  site1 = "ACTAGT",
  site2 = "CTGCAG",
  name_prefix = "pTarget",
  cassette_arc = "shortest",
  sgrna_product_overlap = SGRNA_PRODUCT_OVERLAP
) {
  site1 <- normalize_restriction_site(site1, "site1")
  site2 <- normalize_restriction_site(site2, "site2")
  sgrna_products <- toupper(as.character(sgrna_products))
  left_arm_product <- toupper(as.character(left_arm_product))
  right_arm_product <- toupper(as.character(right_arm_product))
  left_overlap <- sgrna_product_overlap
  if (
    !length(sgrna_products) ||
      length(left_arm_product) != 1L ||
      length(right_arm_product) != 1L ||
      any(!endsWith(sgrna_products, left_overlap)) ||
      !startsWith(left_arm_product, left_overlap) ||
      !endsWith(left_arm_product, bridge) ||
      !startsWith(right_arm_product, bridge)
  ) {
    stop(
      "PCR products do not contain the expected assembly overlaps",
      call. = FALSE
    )
  }
  pair <- find_oriented_restriction_pair(
    plasmid,
    site1,
    site2,
    cassette_arc
  )
  assembled <- paste0(
    sgrna_products,
    substr(left_arm_product, nchar(left_overlap) + 1L, nchar(left_arm_product)),
    substr(right_arm_product, nchar(bridge) + 1L, nchar(right_arm_product))
  )
  inserts <- substr(assembled, 4L, nchar(assembled) - 3L)
  if (
    any(!startsWith(inserts, site1)) ||
      any(!endsWith(inserts, site2))
  ) {
    stop(
      "PCR assembly is not flanked by the expected site1/site2",
      call. = FALSE
    )
  }
  sites <- c(site1, site2)
  check_restriction_sites(left_arm_product, sites, "left_homology_arm")
  check_restriction_sites(
    right_arm_product,
    sites,
    "right_homology_arm",
    list(integer(), nchar(right_arm_product) - nchar(site2) - 2L)
  )
  for (i in seq_along(sgrna_products)) {
    check_restriction_sites(
      sgrna_products[[i]],
      sites,
      paste0("sgRNA_N20_", i),
      list(4L, integer())
    )
    check_restriction_sites(
      assembled[[i]],
      sites,
      paste0("cassette_N20_", i),
      list(4L, nchar(assembled[[i]]) - nchar(site2) - 2L)
    )
    check_restriction_sites(
      paste0(inserts[[i]], pair$backbone),
      sites,
      paste0("pTarget_N20_", i),
      list(1L, nchar(inserts[[i]]) - nchar(site2) + 1L),
      circular = TRUE
    )
  }
  edited <- DNAStringSet(paste0(inserts, pair$backbone))
  names(edited) <- paste0(name_prefix, "_pTarget_N20_", seq_along(edited))
  list(sequences = edited, restriction_pair = pair, assembled = assembled)
}

simulate_full_primer_pcr <- function(
  reaction,
  description,
  location,
  template_amplicon,
  forward_name,
  reverse_name,
  full_forward,
  full_reverse,
  annealing_forward,
  annealing_reverse,
  annealing_temp_c,
  buffer = primer3_buffer_parameters(),
  max_product_size = 2000L,
  processors = 1L
) {
  if (!requireNamespace("DECIPHER", quietly = TRUE)) {
    stop("The DECIPHER R package is not installed", call. = FALSE)
  }
  full_forward <- toupper(as.character(full_forward))
  full_reverse <- toupper(as.character(full_reverse))
  annealing_forward <- toupper(as.character(annealing_forward))
  annealing_reverse <- toupper(as.character(annealing_reverse))
  template_amplicon <- toupper(as.character(template_amplicon))
  if (
    !endsWith(full_forward, annealing_forward) ||
      !endsWith(full_reverse, annealing_reverse) ||
      nchar(template_amplicon) <
        nchar(annealing_forward) + nchar(annealing_reverse) ||
      !startsWith(template_amplicon, annealing_forward) ||
      !endsWith(
        template_amplicon,
        reverse_complement_string(annealing_reverse)
      )
  ) {
    stop(
      sprintf("Invalid primers or template for PCR %s", reaction),
      call. = FALSE
    )
  }

  interior_start <- nchar(annealing_forward) + 1L
  interior_end <- nchar(template_amplicon) - nchar(annealing_reverse)
  interior <- if (interior_start <= interior_end) {
    substr(template_amplicon, interior_start, interior_end)
  } else {
    ""
  }
  # AmplifyDNA cannot match long non-annealing 5' tails on the initial template.
  # After cycle one those tails are incorporated, which is the template modelled.
  primed_template <- paste0(
    full_forward,
    interior,
    reverse_complement_string(full_reverse)
  )
  primers <- DNAStringSet(c(forward = full_forward, reverse = full_reverse))
  templates <- DNAStringSet(c(post_first_cycle = primed_template))
  effective_max <- max(as.integer(max_product_size), nchar(primed_template))
  configure_openprimer_environment()
  products <- DECIPHER::AmplifyDNA(
    primers,
    templates,
    maxProductSize = effective_max,
    annealingTemp = annealing_temp_c,
    P = buffer[["dna_nm"]] * 1e-9,
    ions = 0.2,
    includePrimers = TRUE,
    minEfficiency = 0.001,
    processors = processors
  )
  expected <- which(as.character(products) == primed_template)
  if (length(products) != 1L || length(expected) != 1L) {
    stop(
      sprintf(
        "DECIPHER did not return an unambiguous PCR product for %s",
        reaction
      ),
      call. = FALSE
    )
  }
  product <- products[expected]
  conditions <- paste0(
    "annealing=",
    format(annealing_temp_c, trim = TRUE),
    " C; ",
    "primer=",
    buffer[["dna_nm"]],
    " nM each; ",
    "monovalent=",
    buffer[["monovalent_salt_mm"]],
    " mM; ",
    "Mg=",
    buffer[["divalent_salt_mm"]],
    " mM; ",
    "dNTP=",
    buffer[["dntp_mm"]],
    " mM; ",
    "DECIPHER ions=0.2 M"
  )
  data.frame(
    name = reaction,
    description = description,
    location = location,
    length_bp = length(product[[1]]),
    primers = paste(forward_name, reverse_name, sep = " + "),
    pcr_conditions = conditions,
    sequence = as.character(product[[1]]),
    stringsAsFactors = FALSE
  )
}

model_design_pcr_products <- function(
  input,
  feature,
  pair,
  sgrnas,
  sgrna_reverse,
  arm_primers,
  screening,
  screening_primers,
  edited_genome,
  screening_product_sizes
) {
  max_product_size <- input$parameters$primer_qc$max_product_size
  buffer <- input$parameters$primer3_buffer
  ptarget <- inspect_sgrna_ptarget(
    input$target_plasmid_sequence,
    input$parameters$site1,
    input$parameters$site2,
    input$parameters$ptarget_cassette_arc,
    max_product_size,
    input$parameters
  )
  sgrna_template <- as.character(ptarget$template$sequence)
  if (nchar(sgrna_template) > max_product_size) {
    stop(
      sprintf(
        "sgRNA PCR product (%d bp) exceeds --primer-max-product-size=%d",
        nchar(sgrna_template),
        max_product_size
      ),
      call. = FALSE
    )
  }
  ptarget_location <- paste0(
    input$target_plasmid_name %||% "pTarget",
    ":",
    ptarget$template$start,
    "->",
    ptarget$template$end,
    " (",
    ptarget$template$strand,
    ", circular",
    if (ptarget$template$wraps_origin) {
      ", crosses FASTA origin"
    } else {
      ""
    },
    ")"
  )
  rows <- lapply(seq_along(sgrnas), function(i) {
    simulate_full_primer_pcr(
      paste0("sgRNA_N20_", i),
      paste0("sgRNA cassette PCR for N20_", i),
      ptarget_location,
      sgrna_template,
      names(sgrnas)[[i]],
      names(sgrna_reverse)[[1]],
      sgrnas[[i]],
      sgrna_reverse[[1]],
      ptarget$annealing$forward,
      ptarget$annealing$reverse,
      input$parameters$sgrna_annealing_temp_c,
      buffer,
      max_product_size,
      processors = input$parameters$threads
    )
  })

  genome_name <- input$genome_contig %||% "genome"
  for (i in seq_len(2L)) {
    template <- input$genome[
      pair$genome_start[[i]]:pair$genome_end[[i]]
    ]
    if (feature$strand == "-") {
      template <- reverseComplement(template)
    }
    reaction <- c("left_homology_arm", "right_homology_arm")[[i]]
    rows[[length(rows) + 1L]] <- simulate_full_primer_pcr(
      reaction,
      paste(
        c("Left", "Right")[[i]],
        "homology arm PCR"
      ),
      sprintf(
        "%s:%d-%d (%s)",
        genome_name,
        pair$genome_start[[i]],
        pair$genome_end[[i]],
        feature$strand
      ),
      template,
      names(arm_primers)[[2L * i - 1L]],
      names(arm_primers)[[2L * i]],
      arm_primers[[2L * i - 1L]],
      arm_primers[[2L * i]],
      pair$PRIMER_LEFT_SEQUENCE[[i]],
      pair$PRIMER_RIGHT_SEQUENCE[[i]],
      round(
        min(
          pair$PRIMER_LEFT_TM[[i]],
          pair$PRIMER_RIGHT_TM[[i]]
        ) -
          3,
        1
      ),
      buffer,
      max_product_size,
      processors = input$parameters$threads
    )
  }

  screening_start <- screening$genome_start[[1]]
  original_end <- screening$genome_end[[1]]
  edited_end <- screening_start +
    screening_product_sizes[["successful_insertion_bp"]] -
    1L
  if (edited_end > length(edited_genome[[1]])) {
    stop(
      "Screening PCR product extends beyond the edited genome",
      call. = FALSE
    )
  }
  screening_temp <- round(
    min(
      screening$PRIMER_LEFT_TM[[1]],
      screening$PRIMER_RIGHT_TM[[1]]
    ) -
      3,
    1
  )
  screening_templates <- list(
    original_genome = input$genome[screening_start:original_end],
    edited_genome = edited_genome[[1]][screening_start:edited_end]
  )
  screening_ends <- c(original_end, edited_end)
  screening_descriptions <- c(
    "Original genome screening PCR",
    "Edited genome screening PCR"
  )
  for (i in seq_along(screening_templates)) {
    template_name <- names(screening_templates)[[i]]
    rows[[length(rows) + 1L]] <- simulate_full_primer_pcr(
      paste0("screening_", template_name),
      screening_descriptions[[i]],
      sprintf(
        "%s:%d-%d (+)",
        if (i == 1L) genome_name else "edited_genome",
        screening_start,
        screening_ends[[i]]
      ),
      screening_templates[[i]],
      names(screening_primers)[[1]],
      names(screening_primers)[[2]],
      screening_primers[[1]],
      screening_primers[[2]],
      screening$PRIMER_LEFT_SEQUENCE[[1]],
      screening$PRIMER_RIGHT_SEQUENCE[[1]],
      screening_temp,
      buffer,
      max_product_size,
      processors = input$parameters$threads
    )
  }
  bind_rows(rows)
}

extract_gff_attribute <- function(attributes, attribute_name) {
  pattern <- paste0("(?:^|;)\\s*", attribute_name, "=([^;]+)")
  matches <- regexec(pattern, attributes, perl = TRUE)
  values <- regmatches(attributes, matches)
  vapply(
    values,
    function(x) {
      if (length(x) < 2) NA_character_ else utils::URLdecode(trimws(x[[2]]))
    },
    character(1)
  )
}

read_genome_annotation <- function(path, format = "bakta") {
  format <- tolower(format)
  if (format == "bakta") {
    lines <- readLines(path)
    hash_lines <- grep("^#", lines)
    skip_lines <- if (length(hash_lines)) max(hash_lines) - 1 else 0
    annotation <- read_tsv(path, skip = skip_lines, show_col_types = FALSE) |>
      janitor::clean_names(replace = c("#" = ""))
  } else if (format == "gff") {
    gff_path <- path
    gff_lines <- readLines(path, warn = FALSE)
    fasta_marker <- grep("^##FASTA([[:space:]]|$)", gff_lines)
    if (length(fasta_marker)) {
      gff_path <- tempfile(fileext = ".gff3")
      on.exit(unlink(gff_path, expand = FALSE), add = TRUE)
      writeLines(
        gff_lines[seq_len(fasta_marker[[1]] - 1L)],
        gff_path
      )
    }
    gff <- ape::read.gff(gff_path)
    required <- c("seqid", "type", "start", "end", "strand", "attributes")
    missing <- setdiff(required, names(gff))
    if (length(missing)) {
      stop(
        sprintf(
          "GFF is missing required columns: %s",
          paste(missing, collapse = ", ")
        ),
        call. = FALSE
      )
    }
    annotation <- data.frame(
      seqid = as.character(gff$seqid),
      type = as.character(gff$type),
      start = as.numeric(gff$start),
      stop = as.numeric(gff$end),
      strand = as.character(gff$strand),
      gene = extract_gff_attribute(gff$attributes, "gene"),
      locus_tag = extract_gff_attribute(gff$attributes, "locus_tag"),
      stringsAsFactors = FALSE
    )
  } else {
    stop(
      "Unsupported annotation format. Supported formats: tsv (bakta), gff",
      call. = FALSE
    )
  }
  if (!"type" %in% names(annotation)) annotation$type <- NA_character_
  required <- c("start", "stop", "strand", "gene", "locus_tag")
  missing <- setdiff(required, names(annotation))
  if (length(missing)) {
    stop(
      sprintf(
        "Annotation is missing required columns: %s",
        paste(missing, collapse = ", ")
      ),
      call. = FALSE
    )
  }
  if (!"seqid" %in% names(annotation) && "sequence_id" %in% names(annotation)) {
    annotation$seqid <- as.character(annotation$sequence_id)
  }
  if (!"seqid" %in% names(annotation)) {
    stop(
      "Annotation is missing a seqid or sequence_id column",
      call. = FALSE
    )
  }
  annotation
}

resolve_targets <- function(cli, annotation) {
  targets <- bind_rows(
    data.frame(gene = cli$cds, class = rep("cds", length(cli$cds))),
    data.frame(gene = cli$ncrna, class = rep("ncrna", length(cli$ncrna))),
    data.frame(gene = cli$gene, class = rep("auto", length(cli$gene)))
  )
  targets$feature_index <- vapply(targets$gene, function(name) {
    tryCatch(find_target_feature(annotation, name), error = function(e) NA_integer_)
  }, integer(1))
  types <- annotation$type %||% rep(NA_character_, nrow(annotation))
  normalized <- tolower(trimws(types))
  typed <- any(!is.na(normalized) & nzchar(normalized) & normalized != ".")
  keys <- ifelse(is.na(targets$feature_index), paste0("missing:", targets$gene),
                 paste0("feature:", targets$feature_index))
  rows <- lapply(unique(keys), function(key) {
    group <- targets[keys == key, , drop = FALSE]
    index <- group$feature_index[[1]]
    explicit <- group[group$class != "auto", , drop = FALSE]
    if (length(unique(explicit$class)) > 1L) {
      stop(sprintf("Conflicting --cds and --ncrna strategies for %s",
                   paste(group$gene, collapse = ", ")), call. = FALSE)
    }
    row <- if (nrow(explicit)) explicit[1L, , drop = FALSE] else group[1L, , drop = FALSE]
    original_type <- if (is.na(index)) NA_character_ else types[[index]]
    normalized_type <- if (is.na(index)) NA_character_ else normalized[[index]]
    row$annotation_type <- original_type
    row$strategy_reason <- if (nrow(explicit)) {
      paste0("explicit --", row$class)
    } else if (!typed) {
      "annotation has no types"
    } else if (is.na(index)) {
      "target not found; deferred to feature lookup"
    } else if (is.na(normalized_type) || !nzchar(normalized_type) || normalized_type == ".") {
      "annotation: empty type treated as non-CDS"
    } else {
      paste0("annotation: ", normalized_type)
    }
    if (row$class == "auto") {
      row$class <- if (!typed || isTRUE(normalized_type == "cds")) "cds" else "ncrna"
    }
    row
  })
  bind_rows(rows)
}

find_target_feature <- function(annotation, target_name) {
  by_locus_tag <- which(
    !is.na(annotation$locus_tag) & annotation$locus_tag == target_name
  )
  if (length(by_locus_tag)) {
    return(by_locus_tag[[1]])
  }
  by_gene <- which(!is.na(annotation$gene) & annotation$gene == target_name)
  if (length(by_gene)) {
    return(by_gene[[1]])
  }
  stop(
    sprintf("No gene/feature found with locus_tag or gene: %s", target_name),
    call. = FALSE
  )
}

parse_designer_args <- function(args) {
  parser <- arg_parser("Batch oligo designer")
  parser <- add_argument(
    parser,
    "--genome",
    help = "Genome FASTA paths (space-separated or comma-separated)",
    nargs = Inf
  )
  parser <- add_argument(
    parser,
    "--genome-annotation",
    help = "Annotation paths in the same order as --genome",
    nargs = Inf
  )
  parser <- add_argument(
    parser,
    "--target-plasmid",
    help = "Path to the target plasmid FASTA file"
  )
  # TODO: map enzyme names to recognition sites via a maintained site dictionary.
  parser <- add_argument(
    parser,
    "--site1",
    help = "First restriction-site sequence in insert orientation",
    default = "ACTAGT"
  )
  parser <- add_argument(
    parser,
    "--site2",
    help = "Second restriction-site sequence in insert orientation",
    default = "CTGCAG"
  )
  parser <- add_argument(
    parser,
    "--ptarget-cassette-arc",
    help = "pTarget cassette arc: shortest, forward, or reverse",
    default = "shortest"
  )
  parser <- add_argument(
    parser,
    "--bridge-sequence",
    help = "Bridge DNA sequence (A/C/G/T, at least 3 nt); CDS trims up to 2 nt to preserve phase",
    default = DEFAULT_BRIDGE_SEQUENCE
  )
  parser <- add_argument(
    parser,
    "--sgrna-scaffold",
    help = "Constant sgRNA DNA sequence without N20; must match the pTarget cassette",
    default = SGRNA_SCAFFOLD
  )
  parser <- add_argument(
    parser,
    "--sgrna-forward-annealing",
    help = "sgRNA forward annealing sequence; defaults to the first 36 nt of the scaffold",
    type = "character"
  )
  parser <- add_argument(
    parser,
    "--sgrna-reverse-annealing",
    help = "sgRNA reverse annealing sequence; defaults to reverse complement of the last 23 scaffold nt",
    type = "character"
  )
  parser <- add_argument(
    parser,
    "--sgrna-reverse-overhang",
    help = "sgRNA reverse primer 5-prime tail; its reverse complement overlaps the left arm",
    default = SGRNA_REVERSE_OVERHANG
  )
  parser <- add_argument(
    parser,
    "--sgrna-annealing-temp-c",
    help = "Annealing temperature for the sgRNA-cassette PCR",
    default = 60,
    type = "double"
  )
  parser <- add_argument(
    parser,
    "--output-dir",
    help = "Directory for design results"
  )
  parser <- add_argument(
    parser,
    "--primer-table",
    help = "Previous unique_primers.tsv to extend with this run",
    type = "character"
  )
  parser <- add_argument(
    parser,
    "--cds",
    help = "CDS targets (comma-separated or space-separated)",
    nargs = Inf
  )
  parser <- add_argument(
    parser,
    "--ncrna",
    help = "ncRNA targets (comma-separated or space-separated)",
    nargs = Inf
  )
  parser <- add_argument(parser, "--gene",
    help = "Targets with strategy selected from annotation type", nargs = Inf)
  parser <- add_argument(parser, "--ncrna-neighbor-buffer",
    help = "Minimum retained gap between ncRNA deletion and neighboring features", default = 20)
  parser <- add_argument(parser, "--ncrna-max-n20-attempts",
    help = "Maximum ncRNA N20 sets including the initial set", default = 3)
  parser <- add_argument(
    parser,
    "--cas-plasmid",
    help = "Path to the Cas plasmid FASTA file"
  )
  parser <- add_argument(
    parser,
    "--annotation-format",
    help = "Annotation formats: bakta or gff; one for all genomes or one per genome (default: gff)",
    nargs = Inf
  )
  parser <- add_argument(
    parser,
    "--chopchop-script",
    help = "Path to chopchop.py",
    default = "chopchop/chopchop.py"
  )
  parser <- add_argument(
    parser,
    "--chopchop-python",
    help = "Python 2 executable for CHOPCHOP",
    default = "chopchop-python"
  )
  parser <- add_argument(
    parser,
    "--primer3",
    help = "Path to primer3_core",
    default = "primer3/src/primer3_core"
  )
  primer3_buffer <- primer3_buffer_parameters()
  buffer_flags <- paste0("--primer3-", chartr("_", "-", names(primer3_buffer)))
  parser <- add_argument(
    parser, buffer_flags,
    help = c("Monovalent cation concentration (mM)",
             "Divalent cation (Mg2+) concentration (mM)",
             "Total dNTP concentration (mM)",
             "Effective concentration of each annealing primer (nM)"),
    default = as.list(as.character(primer3_buffer))
  )
  parser <- add_argument(
    parser,
    "--filtering-level",
    help = "Primer QC: 1=lite/report, 2=default/warn, 3=hard/core",
    default = 2L,
    type = "integer"
  )
  parser <- add_argument(
    parser,
    "--n20-mn",
    help = "Minimum number of N20 sequences",
    default = 1L,
    type = "integer"
  )
  parser <- add_argument(
    parser,
    "--n20-strands",
    help = "N20 strand mode: plus, minus, both, or random",
    default = "random"
  )
  parser <- add_argument(
    parser,
    "--n20-offtarget",
    help = "Comma-separated maximum values for MM0, MM1, ...",
    default = "0"
  )
  parser <- add_argument(
    parser,
    "--n20-mid-closeness-max",
    help = "Maximum N20 mid_closeness for CDS (inclusive); 0 disables this filter; ncRNA is unfiltered",
    default = 0.18,
    type = "double"
  )
  parser <- add_argument(
    parser,
    "--cds-fs",
    help = "Require the deleted CDS fragment length to be divisible by three",
    flag = TRUE
  )
  parser <- add_argument(
    parser,
    "--ncrna-fs",
    help = "Require the deleted ncRNA fragment length to be divisible by three",
    flag = TRUE
  )
  parser <- add_argument(
    parser,
    "--left-arm-min",
    help = "Minimum left homology arm length",
    default = 300L,
    type = "integer"
  )
  parser <- add_argument(
    parser,
    "--left-arm-opt",
    help = "Preferred initial left homology arm length",
    default = 350L,
    type = "integer"
  )
  parser <- add_argument(
    parser,
    "--left-arm-max",
    help = "Maximum left homology arm length",
    default = 400L,
    type = "integer"
  )
  parser <- add_argument(
    parser,
    "--right-arm-min",
    help = "Minimum right homology arm length",
    default = 400L,
    type = "integer"
  )
  parser <- add_argument(
    parser,
    "--right-arm-opt",
    help = "Preferred initial right homology arm length",
    default = 450L,
    type = "integer"
  )
  parser <- add_argument(
    parser,
    "--right-arm-max",
    help = "Maximum right homology arm length",
    default = 500L,
    type = "integer"
  )
  parser <- add_argument(
    parser,
    "--n20-arm-min-distance",
    help = "Minimum distance from every N20 to both homology arms",
    default = 40L,
    type = "integer"
  )
  parser <- add_argument(
    parser,
    "--primer-max-mismatches",
    help = "Maximum mismatches per primer binding site",
    default = 2L,
    type = "integer"
  )
  parser <- add_argument(
    parser,
    "--primer-critical-3p-bases",
    help = "Length of the critical primer 3-prime region",
    default = 5L,
    type = "integer"
  )
  parser <- add_argument(
    parser,
    "--primer-max-3p-mismatches",
    help = "Maximum mismatches in the critical 3-prime region",
    default = 0L,
    type = "integer"
  )
  parser <- add_argument(
    parser,
    "--primer-min-product-size",
    help = "Minimum counted PCR product size",
    default = 50L,
    type = "integer"
  )
  parser <- add_argument(
    parser,
    "--primer-max-product-size",
    help = "Maximum counted PCR product size",
    default = 2000L,
    type = "integer"
  )
  parser <- add_argument(
    parser,
    "--primer-max-offtarget-products",
    help = "Maximum allowed non-intended PCR products",
    default = 0L,
    type = "integer"
  )

  generation_defaults <- primer3_generation_defaults()
  generation_keys <- setdiff(
    names(generation_defaults),
    c(
      "max_self_any",
      "max_self_end",
      "pair_max_compl_any",
      "pair_max_compl_end"
    )
  )
  extra_defaults <- c(
    setNames(
      generation_defaults[generation_keys],
      primer3_option_names(generation_keys)
    ),
    list(
      threads = 1L,
      primer_expected_coordinate_tolerance = 0L,
      primer_expected_size_tolerance = 0L,
      primer_hard_max_tm_diff = 5
    )
  )
  for (key in names(extra_defaults)) {
    option <- paste0("--", gsub("_", "-", key))
    parser <- add_argument(
      parser,
      option,
      help = paste("Configure", option),
      default = as.numeric(extra_defaults[[key]]),
      type = "double"
    )
  }

  normalize_scalar <- function(value) {
    if (is.null(value) || length(value) != 1L || is.na(value[[1]])) {
      return(character())
    }
    value <- trimws(as.character(value[[1]]))
    if (nzchar(value)) value else character()
  }
  normalize_targets <- function(value) {
    if (is.null(value) || !length(value)) {
      return(character())
    }
    value <- as.character(value[!is.na(value)])
    targets <- trimws(unlist(
      strsplit(value, ",", fixed = TRUE),
      use.names = FALSE
    ))
    unique(targets[nzchar(targets)])
  }
  normalize_inputs <- function(value, option) {
    if (is.null(value) || !length(value) || all(is.na(value))) {
      return(character())
    }
    fields <- trimws(unlist(strsplit(value, ",", fixed = TRUE), use.names = FALSE))
    if (anyNA(value) || any(!nzchar(fields)) ||
        any(!nzchar(trimws(value))) || any(grepl(",\\s*$", value))) {
      stop(sprintf("%s cannot contain empty entries", option), call. = FALSE)
    }
    fields
  }
  parse_offtarget_thresholds <- function(value) {
    value <- normalize_scalar(value)
    if (!length(value)) {
      stop("--n20-offtarget cannot be empty", call. = FALSE)
    }
    fields <- trimws(strsplit(value, ",", fixed = TRUE)[[1]])
    if (!length(fields) || any(!nzchar(fields))) {
      stop(
        "--n20-offtarget must be a comma-separated list of integers",
        call. = FALSE
      )
    }
    thresholds <- suppressWarnings(as.numeric(fields))
    if (
      anyNA(thresholds) ||
        any(thresholds < 0) ||
        any(thresholds != as.integer(thresholds))
    ) {
      stop(
        "--n20-offtarget only accepts non-negative integers",
        call. = FALSE
      )
    }
    as.integer(thresholds)
  }
  validate_arm_lengths <- function(side, minimum, preferred, maximum) {
    values <- c(minimum, preferred, maximum)
    if (anyNA(values) || any(values < 1L) || !identical(values, sort(values))) {
      stop(
        sprintf(
          "The %s arm requires 0 < min <= opt <= max",
          side
        ),
        call. = FALSE
      )
    }
    as.integer(values)
  }

  # Keep signed values such as -Inf from expanding into argparser short flags.
  buffer_positions <- which(head(args, -1L) %in% buffer_flags) + 1L
  args[buffer_positions] <- sub("^-(?=[^-])", " -", args[buffer_positions], perl = TRUE)
  parsed <- parse_args(parser, args)
  for (key in names(primer3_buffer)) {
    value <- suppressWarnings(as.numeric(parsed[[paste0("primer3_", key)]]))
    positive <- key == "dna_nm"
    if (length(value) != 1L || !is.finite(value) || value < 0 || (positive && value == 0)) {
      stop(sprintf("--primer3-%s must be a finite %s number", chartr("_", "-", key),
                   if (positive) "positive" else "non-negative"), call. = FALSE)
    }
    primer3_buffer[[key]] <- value
  }
  for (key in names(extra_defaults)) {
    value <- parsed[[key]]
    minimum <- if (
      key %in%
        c(
          "threads",
          "primer3_min_size",
          "primer3_opt_size",
          "primer3_max_size",
          "primer3_max_poly_x",
          "primer3_num_return",
          "screening_flank",
          "screening_product_slack",
          "screening_num_return"
        )
    ) {
      1
    } else {
      0
    }
    if (
      length(value) != 1L ||
        !is.finite(value) ||
        value < minimum ||
        (is.integer(extra_defaults[[key]]) &&
          (value != floor(value) || value > .Machine$integer.max))
    ) {
      stop(sprintf("Invalid --%s", gsub("_", "-", key)), call. = FALSE)
    }
    if (is.integer(extra_defaults[[key]])) parsed[[key]] <- as.integer(value)
  }
  primer3_values <- setNames(
    lapply(primer3_option_names(generation_keys), function(key) parsed[[key]]),
    generation_keys
  )
  if (
    primer3_values$min_size > primer3_values$opt_size ||
      primer3_values$opt_size > primer3_values$max_size
  ) {
    stop(
      "Required: --primer3-min-size <= --primer3-opt-size <= --primer3-max-size",
      call. = FALSE
    )
  }
  if (
    primer3_values$min_tm <= 0 ||
      primer3_values$min_tm > primer3_values$opt_tm ||
      primer3_values$opt_tm > primer3_values$max_tm ||
      primer3_values$max_tm >= 100
  ) {
    stop(
      "Required: 0 < --primer3-min-tm <= --primer3-opt-tm <= --primer3-max-tm < 100",
      call. = FALSE
    )
  }
  if (
    primer3_values$min_gc > primer3_values$max_gc || primer3_values$max_gc > 100
  ) {
    stop(
      "Required: 0 <= --primer3-min-gc <= --primer3-max-gc <= 100",
      call. = FALSE
    )
  }
  if (primer3_values$gc_clamp > primer3_values$max_size) {
    stop("--primer3-gc-clamp must be <= --primer3-max-size", call. = FALSE)
  }
  annotation_format <- tolower(normalize_inputs(parsed$annotation_format, "--annotation-format"))
  if (!length(annotation_format)) annotation_format <- "gff"
  if (any(!annotation_format %in% c("bakta", "gff"))) {
    stop(
      "Invalid --annotation-format. Allowed values: bakta, gff",
      call. = FALSE
    )
  }
  n20_mn <- as.integer(parsed$n20_mn)
  if (length(n20_mn) != 1L || is.na(n20_mn) || n20_mn < 1L) {
    stop("--n20-mn must be a positive integer", call. = FALSE)
  }
  n20_strands <- tolower(normalize_scalar(parsed$n20_strands))
  strand_aliases <- c(
    "+" = "plus",
    "plus" = "plus",
    "-" = "minus",
    "minus" = "minus",
    "both" = "both",
    "any" = "random",
    "random" = "random"
  )
  if (
    length(n20_strands) != 1L ||
      !n20_strands %in% names(strand_aliases)
  ) {
    stop(
      "Invalid --n20-strands. Allowed values: plus, minus, both, random",
      call. = FALSE
    )
  }
  n20_strands <- unname(strand_aliases[[n20_strands]])
  filtering_level <- as.integer(parsed$filtering_level)
  if (
    length(filtering_level) != 1L ||
      is.na(filtering_level) ||
      !filtering_level %in% 1:3
  ) {
    stop("--filtering-level must be 1, 2 or 3", call. = FALSE)
  }
  sgrna_annealing_temp_c <- as.numeric(parsed$sgrna_annealing_temp_c)
  if (
    length(sgrna_annealing_temp_c) != 1L ||
      !is.finite(sgrna_annealing_temp_c) ||
      sgrna_annealing_temp_c <= 0 ||
      sgrna_annealing_temp_c >= 100
  ) {
    stop(
      "--sgrna-annealing-temp-c must be between 0 and 100",
      call. = FALSE
    )
  }
  ptarget_cassette_arc <- tolower(normalize_scalar(parsed$ptarget_cassette_arc))
  if (
    length(ptarget_cassette_arc) != 1L ||
      !ptarget_cassette_arc %in% c("shortest", "forward", "reverse")
  ) {
    stop(
      "--ptarget-cassette-arc must be shortest, forward or reverse",
      call. = FALSE
    )
  }
  left_arm <- validate_arm_lengths(
    "left",
    parsed$left_arm_min,
    parsed$left_arm_opt,
    parsed$left_arm_max
  )
  right_arm <- validate_arm_lengths(
    "right",
    parsed$right_arm_min,
    parsed$right_arm_opt,
    parsed$right_arm_max
  )
  n20_arm_min_distance <- as.integer(parsed$n20_arm_min_distance)
  if (
    length(n20_arm_min_distance) != 1L ||
      is.na(n20_arm_min_distance) ||
      n20_arm_min_distance < 0L
  ) {
    stop(
      "--n20-arm-min-distance must be a non-negative integer",
      call. = FALSE
    )
  }
  qc_values <- c(
    max_mismatches = parsed$primer_max_mismatches,
    critical_3p_bases = parsed$primer_critical_3p_bases,
    max_3p_mismatches = parsed$primer_max_3p_mismatches,
    min_product_size = parsed$primer_min_product_size,
    max_product_size = parsed$primer_max_product_size,
    max_allowed_offtarget_products = parsed$primer_max_offtarget_products
  )
  qc_values <- setNames(as.integer(qc_values), names(qc_values))
  if (
    anyNA(qc_values) ||
      any(qc_values < 0L) ||
      qc_values[["critical_3p_bases"]] < 1L ||
      qc_values[["min_product_size"]] < 1L ||
      qc_values[["min_product_size"]] > qc_values[["max_product_size"]] ||
      qc_values[["max_3p_mismatches"]] > qc_values[["critical_3p_bases"]]
  ) {
    stop("Invalid primer specificity QC parameters", call. = FALSE)
  }

  bridge_sequence <- normalize_restriction_site(
    parsed$bridge_sequence,
    "--bridge-sequence"
  )
  if (nchar(bridge_sequence) < 3L) {
    stop("--bridge-sequence must contain at least 3 nt", call. = FALSE)
  }
  sgrna_settings <- sgrna_sequence_settings(
    parsed$sgrna_scaffold,
    if (is.na(parsed$sgrna_forward_annealing)) {
      NULL
    } else {
      parsed$sgrna_forward_annealing
    },
    if (is.na(parsed$sgrna_reverse_annealing)) {
      NULL
    } else {
      parsed$sgrna_reverse_annealing
    },
    parsed$sgrna_reverse_overhang
  )
  n20_mid_closeness_max <- as.numeric(parsed$n20_mid_closeness_max)
  if (
    length(n20_mid_closeness_max) != 1L ||
      !is.finite(n20_mid_closeness_max) ||
      n20_mid_closeness_max < 0
  ) {
    stop(
      "--n20-mid-closeness-max must be a finite non-negative number",
      call. = FALSE
    )
  }

  ncrna_options <- c(neighbor_buffer = parsed$ncrna_neighbor_buffer,
                     max_n20_attempts = parsed$ncrna_max_n20_attempts)
  if (any(!is.finite(ncrna_options)) || any(ncrna_options != floor(ncrna_options)) ||
      any(ncrna_options > .Machine$integer.max) ||
      ncrna_options[["neighbor_buffer"]] < 0 || ncrna_options[["max_n20_attempts"]] < 1) {
    stop("--ncrna-neighbor-buffer must be a non-negative integer; --ncrna-max-n20-attempts must be a positive integer", call. = FALSE)
  }
  values <- c(
    sgrna_settings,
    list(
      genome = normalize_inputs(parsed$genome, "--genome"),
      genome_annotation = normalize_inputs(parsed$genome_annotation, "--genome-annotation"),
      target_plasmid = normalize_scalar(parsed$target_plasmid),
      site1 = normalize_restriction_site(parsed$site1, "--site1"),
      site2 = normalize_restriction_site(parsed$site2, "--site2"),
      ptarget_cassette_arc = ptarget_cassette_arc,
      sgrna_annealing_temp_c = sgrna_annealing_temp_c,
      bridge_sequence = bridge_sequence,
      n20_mid_closeness_max = n20_mid_closeness_max,
      output_dir = normalize_scalar(parsed$output_dir),
      primer_table = normalize_scalar(parsed$primer_table),
      cds = normalize_targets(parsed$cds),
      ncrna = normalize_targets(parsed$ncrna),
      gene = normalize_targets(parsed$gene),
      ncrna_neighbor_buffer = as.integer(ncrna_options[["neighbor_buffer"]]),
      ncrna_max_n20_attempts = as.integer(ncrna_options[["max_n20_attempts"]]),
      cas_plasmid = normalize_scalar(parsed$cas_plasmid),
      annotation_format = annotation_format,
      chopchop_script = normalize_scalar(parsed$chopchop_script),
      chopchop_python = normalize_scalar(parsed$chopchop_python),
      primer3 = normalize_scalar(parsed$primer3),
      filtering_level = filtering_level,
      n20_mn = n20_mn,
      n20_strands = n20_strands,
      n20_offtarget = parse_offtarget_thresholds(parsed$n20_offtarget),
      cds_fs = isTRUE(parsed$cds_fs),
      ncrna_fs = isTRUE(parsed$ncrna_fs),
      left_arm = setNames(left_arm, c("min", "opt", "max")),
      right_arm = setNames(right_arm, c("min", "opt", "max")),
      n20_arm_min_distance = n20_arm_min_distance,
      threads = parsed$threads,
      primer3_buffer = primer3_buffer,
      primer3_generation = utils::modifyList(
        generation_defaults,
        primer3_values
      ),
      primer_qc = utils::modifyList(
        primer_qc_defaults(),
        c(
          as.list(qc_values),
          list(
            expected_coordinate_tolerance = parsed$primer_expected_coordinate_tolerance,
            expected_size_tolerance = parsed$primer_expected_size_tolerance,
            hard_max_tm_diff = parsed$primer_hard_max_tm_diff
          )
        )
      )
    )
  )
  if (values$site1 == values$site2) {
    stop("--site1 and --site2 must be different", call. = FALSE)
  }

  required <- c("genome", "genome_annotation", "target_plasmid", "output_dir")
  required_options <- c(
    "--genome",
    "--genome-annotation",
    "--target-plasmid",
    "--output-dir"
  )
  missing <- required_options[
    vapply(values[required], length, integer(1)) == 0L
  ]
  if (length(missing)) {
    stop(
      sprintf("Missing arguments: %s", paste(missing, collapse = ", ")),
      call. = FALSE
    )
  }
  if (length(values$genome_annotation) != length(values$genome)) {
    stop("--genome-annotation must provide one annotation per genome, in the same order",
         call. = FALSE)
  }
  if (!length(values$annotation_format) %in% c(1L, length(values$genome))) {
    stop("--annotation-format must provide one format for all genomes or one per genome",
         call. = FALSE)
  }
  genome_names <- tools::file_path_sans_ext(basename(values$genome))
  if (length(genome_names) > 1L &&
      (any(!nzchar(genome_names) | genome_names %in% c(".", "..")) ||
       any(grepl("[;\t\r\n]", genome_names)) ||
       anyDuplicated(tolower(genome_names)))) {
    stop("Multiple genomes must have distinct, non-empty filenames without semicolons, tabs or newlines",
         call. = FALSE)
  }
  if (length(genome_names) > 1L &&
      any(tolower(genome_names) %in% c("design_summary.tsv", "unique_primers.tsv"))) {
    stop("Genome filenames must not conflict with root reports: design_summary.tsv, unique_primers.tsv",
         call. = FALSE)
  }
  if (!length(values$cds) && !length(values$ncrna) && !length(values$gene)) {
    stop("At least one of --cds, --ncrna or --gene is required", call. = FALSE)
  }
  values
}

run_tool <- function(command, args, stdout = "", stderr = "") {
  status <- system2(command, args = args, stdout = stdout, stderr = stderr)
  if (status != 0) {
    stop(
      sprintf("External command failed (%s): %s", status, command),
      call. = FALSE
    )
  }
  invisible(TRUE)
}

primer3_buffer_parameters <- function() {
  c(
    monovalent_salt_mm = 50,
    divalent_salt_mm = 1.5,
    dntp_mm = 0.6,
    dna_nm = 50
  )
}

primer3_generation_defaults <- function() {
  list(
    min_size = 18L,
    opt_size = 21L,
    max_size = 27L,
    min_tm = 55,
    opt_tm = 60,
    max_tm = 65,
    max_tm_diff = 8,
    min_gc = 30,
    max_gc = 70,
    gc_clamp = 0L,
    max_poly_x = 5L,
    max_self_any = 12,
    max_self_end = 8,
    pair_max_compl_any = 12,
    pair_max_compl_end = 8,
    num_return = 10L,
    screening_flank = 250L,
    screening_product_slack = 200L,
    screening_num_return = 10L
  )
}

primer3_option_names <- function(keys) {
  ifelse(startsWith(keys, "screening_"), keys, paste0("primer3_", keys))
}

primer_qc_defaults <- function() {
  list(
    max_mismatches = 2L,
    critical_3p_bases = 5L,
    max_3p_mismatches = 0L,
    min_product_size = 50L,
    max_product_size = 2000L,
    max_allowed_offtarget_products = 0L,
    expected_coordinate_tolerance = 0L,
    expected_size_tolerance = 0L,
    hard_max_tm_diff = 5,
    primer_efficiency_min = 0.001,
    openprimer_profile = "C_Taq_PCR_high_stringency.xml",
    openprimer_critical_annealing = c(
      "primer_length",
      "gc_ratio",
      "gc_clamp",
      "no_runs",
      "no_repeats",
      "melting_temp_range",
      "melting_temp_diff"
    ),
    openprimer_critical_full = c(
      "self_dimerization",
      "cross_dimerization",
      "secondary_structure"
    ),
    openprimer_soft_constraints = character()
  )
}

filtering_level_name <- function(level) {
  names <- c("lite", "default", "hard")
  level <- as.integer(level)
  if (length(level) != 1L || is.na(level) || !level %in% seq_along(names)) {
    stop("filtering_level must be 1, 2 or 3", call. = FALSE)
  }
  names[[level]]
}

make_specificity_references <- function(
  genome,
  target_plasmid,
  cas_plasmid = NULL
) {
  inputs <- list(
    genome = list(path = genome, topology = "linear"),
    target_plasmid = list(path = target_plasmid, topology = "circular"),
    cas_plasmid = list(path = cas_plasmid, topology = "circular")
  )
  records <- list()
  for (reference_type in names(inputs)) {
    input <- inputs[[reference_type]]
    if (
      is.null(input$path) ||
        !length(input$path) ||
        is.na(input$path) ||
        !nzchar(input$path)
    ) {
      next
    }
    sequences <- readDNAStringSet(input$path)
    if (!length(sequences)) {
      stop(
        sprintf("FASTA contains no records: %s", input$path),
        call. = FALSE
      )
    }
    source_names <- names(sequences)
    missing_names <- is.na(source_names) | !nzchar(source_names)
    source_names[missing_names] <- paste0("record_", which(missing_names))
    for (i in seq_along(sequences)) {
      records[[length(records) + 1L]] <- data.frame(
        reference_id = paste(reference_type, source_names[[i]], sep = "::"),
        reference_type = reference_type,
        topology = input$topology,
        source_name = source_names[[i]],
        source_length = length(sequences[[i]]),
        source_path = input$path,
        stringsAsFactors = FALSE
      )
      records[[length(records)]]$sequence <- I(list(sequences[[i]]))
    }
  }
  references <- bind_rows(records)
  if (!nrow(references) || anyDuplicated(references$reference_id)) {
    stop(
      "Could not create a unique set of specificity references",
      call. = FALSE
    )
  }
  references
}

reference_digest <- function(references) {
  digest::digest(list(
    references$reference_id,
    references$reference_type,
    references$topology,
    vapply(references$sequence, as.character, character(1))
  ))
}

extend_reference_for_pcr <- function(
  reference,
  max_product_size,
  primer_length
) {
  sequence <- reference$sequence[[1]]
  original_length <- reference$source_length[[1]]
  if (reference$topology[[1]] != "circular") {
    return(sequence)
  }
  extension_length <- min(
    original_length,
    max_product_size + primer_length - 1L
  )
  DNAString(paste0(
    as.character(sequence),
    substr(as.character(sequence), 1L, extension_length)
  ))
}

iupac_mismatch_positions <- function(pattern, observed) {
  pattern <- strsplit(toupper(pattern), "", fixed = TRUE)[[1]]
  observed <- strsplit(toupper(observed), "", fixed = TRUE)[[1]]
  codes <- IUPAC_CODE_MAP
  compatible <- mapply(
    function(x, y) {
      x_bases <- strsplit(unname(codes[[x]]), "", fixed = TRUE)[[1]]
      y_bases <- strsplit(unname(codes[[y]]), "", fixed = TRUE)[[1]]
      length(intersect(x_bases, y_bases)) > 0L
    },
    pattern,
    observed,
    USE.NAMES = FALSE
  )
  which(!compatible)
}

enumerate_primer_binding_sites <- function(
  primer_sequence,
  primer_id,
  references,
  config = primer_qc_defaults()
) {
  primer_sequence <- toupper(as.character(primer_sequence))
  primer_length <- nchar(primer_sequence)
  if (primer_length < 1L) {
    stop("Empty primer sequence", call. = FALSE)
  }
  strand_patterns <- list(
    `+` = primer_sequence,
    `-` = as.character(reverseComplement(DNAString(primer_sequence)))
  )
  sites <- list()
  for (i in seq_len(nrow(references))) {
    reference <- references[i, , drop = FALSE]
    subject <- extend_reference_for_pcr(
      reference,
      config$max_product_size,
      primer_length
    )
    original_length <- reference$source_length[[1]]
    for (strand in names(strand_patterns)) {
      pattern <- strand_patterns[[strand]]
      hits <- matchPattern(
        DNAString(pattern),
        subject,
        algorithm = "auto",
        max.mismatch = config$max_mismatches,
        with.indels = FALSE,
        fixed = FALSE
      )
      if (!length(hits)) {
        next
      }
      for (j in seq_along(hits)) {
        raw_start <- start(hits)[[j]]
        raw_end <- end(hits)[[j]]
        if (
          reference$topology[[1]] == "circular" &&
            raw_start > original_length + config$max_product_size
        ) {
          next
        }
        observed <- as.character(subseq(subject, raw_start, raw_end))
        pattern_mismatches <- iupac_mismatch_positions(pattern, observed)
        primer_mismatches <- if (strand == "+") {
          pattern_mismatches
        } else {
          primer_length - pattern_mismatches + 1L
        }
        primer_mismatches <- sort(primer_mismatches)
        critical_start <- max(1L, primer_length - config$critical_3p_bases + 1L)
        normalized_start <- if (reference$topology[[1]] == "circular") {
          (raw_start - 1L) %% original_length + 1L
        } else {
          raw_start
        }
        normalized_end <- if (reference$topology[[1]] == "circular") {
          (raw_end - 1L) %% original_length + 1L
        } else {
          raw_end
        }
        sites[[length(sites) + 1L]] <- data.frame(
          site_id = paste(
            primer_id,
            reference$reference_id[[1]],
            strand,
            raw_start,
            raw_end,
            sep = ":"
          ),
          primer_id = primer_id,
          reference_id = reference$reference_id[[1]],
          reference_type = reference$reference_type[[1]],
          start = normalized_start,
          end = normalized_end,
          strand = strand,
          mismatches = length(primer_mismatches),
          mismatch_positions = paste(primer_mismatches, collapse = ","),
          mismatches_3p = sum(primer_mismatches >= critical_start),
          passes_3p = sum(primer_mismatches >= critical_start) <=
            config$max_3p_mismatches,
          circular_wrap = raw_end > original_length,
          duplicated_circular_hit = raw_start > original_length,
          raw_start = raw_start,
          raw_end = raw_end,
          stringsAsFactors = FALSE
        )
      }
    }
  }
  if (!length(sites)) {
    return(data.frame(
      site_id = character(),
      primer_id = character(),
      reference_id = character(),
      reference_type = character(),
      start = integer(),
      end = integer(),
      strand = character(),
      mismatches = integer(),
      mismatch_positions = character(),
      mismatches_3p = integer(),
      passes_3p = logical(),
      circular_wrap = logical(),
      duplicated_circular_hit = logical(),
      raw_start = integer(),
      raw_end = integer(),
      stringsAsFactors = FALSE
    ))
  }
  bind_rows(sites)
}

empty_amplicon_table <- function() {
  data.frame(
    reference_id = character(),
    reference_type = character(),
    start = integer(),
    end = integer(),
    product_size = integer(),
    sequence = character(),
    circular_wrap = logical(),
    invalid_size = logical(),
    forward_site_id = character(),
    reverse_site_id = character(),
    forward_mismatches_3p = integer(),
    reverse_mismatches_3p = integer(),
    duplicated_circular_hit = logical(),
    stringsAsFactors = FALSE
  )
}

enumerate_primer_amplicons <- function(sites, references, config) {
  products <- list()
  for (reference_id in unique(sites$reference_id)) {
    reference <- references[
      references$reference_id == reference_id,
      ,
      drop = FALSE
    ]
    reference_sites <- sites[
      sites$reference_id == reference_id & sites$passes_3p,
      ,
      drop = FALSE
    ]
    forward_sites <- reference_sites[reference_sites$primer_id == "forward", ]
    reverse_sites <- reference_sites[reference_sites$primer_id == "reverse", ]
    if (!nrow(forward_sites) || !nrow(reverse_sites)) {
      next
    }
    subject <- extend_reference_for_pcr(
      reference,
      config$max_product_size,
      max(forward_sites$raw_end - forward_sites$raw_start + 1L)
    )
    original_length <- reference$source_length[[1]]
    for (fi in seq_len(nrow(forward_sites))) {
      for (ri in seq_len(nrow(reverse_sites))) {
        forward_site <- forward_sites[fi, , drop = FALSE]
        reverse_site <- reverse_sites[ri, , drop = FALSE]
        if (
          forward_site$strand[[1]] == "+" &&
            reverse_site$strand[[1]] == "-"
        ) {
          raw_start <- forward_site$raw_start[[1]]
          raw_end <- reverse_site$raw_end[[1]]
          product_orientation <- "+"
        } else if (
          forward_site$strand[[1]] == "-" &&
            reverse_site$strand[[1]] == "+"
        ) {
          raw_start <- reverse_site$raw_start[[1]]
          raw_end <- forward_site$raw_end[[1]]
          product_orientation <- "-"
        } else {
          next
        }
        if (raw_start > raw_end) {
          next
        }
        product_size <- raw_end - raw_start + 1L
        if (
          reference$topology[[1]] == "circular" &&
            (raw_start > original_length || product_size > original_length)
        ) {
          next
        }
        if (raw_end > length(subject)) {
          next
        }
        products[[length(products) + 1L]] <- data.frame(
          reference_id = reference_id,
          reference_type = reference$reference_type[[1]],
          start = if (reference$topology[[1]] == "circular") {
            (raw_start - 1L) %% original_length + 1L
          } else {
            raw_start
          },
          end = if (reference$topology[[1]] == "circular") {
            (raw_end - 1L) %% original_length + 1L
          } else {
            raw_end
          },
          product_size = product_size,
          sequence = if (
            product_size < config$min_product_size ||
              product_size > config$max_product_size
          ) {
            NA_character_
          } else if (product_orientation == "+") {
            as.character(subseq(subject, raw_start, raw_end))
          } else {
            as.character(reverseComplement(subseq(subject, raw_start, raw_end)))
          },
          circular_wrap = raw_end > original_length,
          invalid_size = product_size < config$min_product_size ||
            product_size > config$max_product_size,
          forward_site_id = forward_site$site_id[[1]],
          reverse_site_id = reverse_site$site_id[[1]],
          forward_mismatches_3p = forward_site$mismatches_3p[[1]],
          reverse_mismatches_3p = reverse_site$mismatches_3p[[1]],
          duplicated_circular_hit = FALSE,
          stringsAsFactors = FALSE
        )
      }
    }
  }
  if (!length(products)) {
    return(empty_amplicon_table())
  }
  products <- bind_rows(products)
  key <- paste(
    products$reference_id,
    products$start,
    products$end,
    products$product_size,
    sep = ":"
  )
  products$duplicated_circular_hit <- duplicated(key)
  products[!products$duplicated_circular_hit, , drop = FALSE]
}

match_probe_pair_all_references <- function(
  forward_probe,
  reverse_probe,
  references,
  config = primer_qc_defaults()
) {
  products <- list()
  max_primer_length <- max(nchar(c(forward_probe, reverse_probe)))
  for (i in seq_len(nrow(references))) {
    reference <- references[i, , drop = FALSE]
    subject <- extend_reference_for_pcr(
      reference,
      config$max_product_size,
      max_primer_length
    )
    views <- matchProbePair(
      Fprobe = DNAString(forward_probe),
      Rprobe = DNAString(reverse_probe),
      subject = subject,
      algorithm = "auto",
      max.mismatch = config$max_mismatches,
      with.indels = FALSE,
      fixed = FALSE
    )
    if (!length(views)) {
      next
    }
    original_length <- reference$source_length[[1]]
    for (j in seq_along(views)) {
      raw_start <- start(views)[[j]]
      raw_end <- end(views)[[j]]
      product_size <- width(views)[[j]]
      if (
        reference$topology[[1]] == "circular" &&
          (raw_start > original_length || product_size > original_length)
      ) {
        next
      }
      products[[length(products) + 1L]] <- data.frame(
        reference_id = reference$reference_id[[1]],
        reference_type = reference$reference_type[[1]],
        start = if (reference$topology[[1]] == "circular") {
          (raw_start - 1L) %% original_length + 1L
        } else {
          raw_start
        },
        end = if (reference$topology[[1]] == "circular") {
          (raw_end - 1L) %% original_length + 1L
        } else {
          raw_end
        },
        product_size = product_size,
        sequence = as.character(views[[j]]),
        circular_wrap = raw_end > original_length,
        invalid_size = product_size < config$min_product_size ||
          product_size > config$max_product_size,
        stringsAsFactors = FALSE
      )
    }
  }
  if (!length(products)) {
    return(empty_amplicon_table()[, c(
      "reference_id",
      "reference_type",
      "start",
      "end",
      "product_size",
      "sequence",
      "circular_wrap",
      "invalid_size"
    )])
  }
  products <- bind_rows(products)
  key <- paste(
    products$reference_id,
    products$start,
    products$end,
    products$product_size,
    sep = ":"
  )
  products[!duplicated(key), , drop = FALSE]
}

expected_product_match <- function(amplicons, expected_product, config) {
  if (!nrow(amplicons)) {
    return(logical())
  }
  coordinate_tolerance <- expected_product$coordinate_tolerance %||%
    config$expected_coordinate_tolerance
  size_tolerance <- expected_product$size_tolerance %||%
    config$expected_size_tolerance
  start_range <- expected_product$start_range %||%
    c(
      expected_product$start - coordinate_tolerance,
      expected_product$start + coordinate_tolerance
    )
  end_range <- expected_product$end_range %||%
    c(
      expected_product$end - coordinate_tolerance,
      expected_product$end + coordinate_tolerance
    )
  size_range <- expected_product$size_range %||%
    c(
      expected_product$size - size_tolerance,
      expected_product$size + size_tolerance
    )
  amplicons$reference_id == expected_product$reference_id &
    amplicons$start >= min(start_range) &
    amplicons$start <= max(start_range) &
    amplicons$end >= min(end_range) &
    amplicons$end <= max(end_range) &
    amplicons$product_size >= min(size_range) &
    amplicons$product_size <= max(size_range) &
    !amplicons$invalid_size
}

evaluate_pair_specificity <- function(
  forward_probe,
  reverse_probe,
  references,
  expected_product,
  config = primer_qc_defaults(),
  binding_site_cache = NULL,
  reference_key = NULL
) {
  if (!is.null(binding_site_cache) && is.null(reference_key)) {
    reference_key <- reference_digest(references)
  }
  find_sites <- function(probe, primer_id) {
    if (is.null(binding_site_cache)) {
      return(enumerate_primer_binding_sites(
        probe,
        primer_id,
        references,
        config
      ))
    }
    key <- paste0(
      "binding_sites:",
      digest::digest(list(
        reference_key,
        toupper(as.character(probe)),
        primer_id,
        config[c(
          "max_mismatches",
          "critical_3p_bases",
          "max_3p_mismatches",
          "max_product_size"
        )]
      ))
    )
    if (!exists(key, binding_site_cache, inherits = FALSE)) {
      assign(
        key,
        enumerate_primer_binding_sites(probe, primer_id, references, config),
        binding_site_cache
      )
    }
    get(key, binding_site_cache, inherits = FALSE)
  }
  sites <- bind_rows(
    find_sites(forward_probe, "forward"),
    find_sites(reverse_probe, "reverse")
  )
  amplicons <- enumerate_primer_amplicons(sites, references, config)
  reduced <- match_probe_pair_all_references(
    forward_probe,
    reverse_probe,
    references,
    config
  )
  if (nrow(amplicons)) {
    reduced_key <- paste(
      reduced$reference_id,
      reduced$start,
      reduced$end,
      reduced$product_size,
      sep = ":"
    )
    amplicon_key <- paste(
      amplicons$reference_id,
      amplicons$start,
      amplicons$end,
      amplicons$product_size,
      sep = ":"
    )
    amplicons$in_match_probe_pair <- amplicon_key %in% reduced_key
    amplicons$intended <- expected_product_match(
      amplicons,
      expected_product,
      config
    )
    amplicons$off_target <- !amplicons$intended
    amplicons$rejection_reason <- ifelse(
      amplicons$intended,
      "",
      ifelse(
        amplicons$invalid_size,
        "invalid_product_size",
        "off_target_product"
      )
    )
  } else {
    amplicons$in_match_probe_pair <- logical()
    amplicons$intended <- logical()
    amplicons$off_target <- logical()
    amplicons$rejection_reason <- character()
  }
  intended_count <- sum(amplicons$intended)
  allowed_expected <- expected_product$allowed_products %||% 1L
  valid_offtargets <- amplicons$off_target & !amplicons$invalid_size
  offtarget_count <- sum(valid_offtargets)
  high_risk <- valid_offtargets &
    amplicons$forward_mismatches_3p == 0L &
    amplicons$reverse_mismatches_3p == 0L
  offtarget_site_ids <- unique(c(
    amplicons$forward_site_id[valid_offtargets],
    amplicons$reverse_site_id[valid_offtargets]
  ))
  perfect_3p_sites <- sites$site_id %in%
    offtarget_site_ids &
    sites$mismatches_3p == 0L
  reasons <- character()
  if (intended_count < 1L) {
    reasons <- c(reasons, "expected_product_not_found")
  }
  if (intended_count > allowed_expected) {
    reasons <- c(reasons, "too_many_expected_products")
  }
  if (offtarget_count > config$max_allowed_offtarget_products) {
    reasons <- c(reasons, sprintf("off_target_products=%d", offtarget_count))
  }
  report_site_key <- paste(
    sites$primer_id,
    sites$reference_id,
    sites$start,
    sites$end,
    sites$strand,
    sites$mismatches,
    sites$mismatch_positions,
    sep = ":"
  )
  list(
    passed = !length(reasons),
    rejection_reason = paste(reasons, collapse = ";"),
    binding_sites = sites[!duplicated(report_site_key), , drop = FALSE],
    amplicons = amplicons,
    match_probe_pair_amplicons = reduced,
    n_high_risk_offtarget_products = sum(high_risk),
    n_all_offtarget_products = offtarget_count,
    n_perfect_3p_offtarget_sites = sum(perfect_3p_sites),
    n_expected_products = intended_count,
    n_reduced_matches_missed = sum(!amplicons$in_match_probe_pair)
  )
}

assert_openprimer_constraints <- function(
  active_constraints,
  required_constraints
) {
  missing <- setdiff(required_constraints, active_constraints)
  if (length(missing)) {
    stop(
      sprintf(
        paste(
          "openPrimeR disabled required constraints: %s.",
          "Check external programs before running primer QC"
        ),
        paste(missing, collapse = ", ")
      ),
      call. = FALSE
    )
  }
  invisible(TRUE)
}

configure_openprimer_environment <- function() {
  current <- Sys.getenv("UNAFOLDDAT", unset = "")
  if (nzchar(current) && file.exists(file.path(current, "stack.DAT"))) {
    return(invisible(current))
  }
  hybrid_min <- Sys.which("hybrid-min")
  candidates <- unique(c(
    if (nzchar(hybrid_min)) {
      file.path(dirname(dirname(hybrid_min)), "share", "oligoarrayaux")
    },
    "/usr/local/share/oligoarrayaux"
  ))
  candidates <- candidates[
    file.exists(file.path(candidates, "stack.DAT")) &
      file.exists(file.path(candidates, "miscloop.DAT"))
  ]
  if (length(candidates)) {
    Sys.setenv(UNAFOLDDAT = candidates[[1]])
    return(invisible(candidates[[1]]))
  }
  invisible("")
}

validate_openprimer_tools <- function(required_constraints) {
  configure_openprimer_environment()
  constraint_tools <- list(
    melting_temp_range = c(MELTING = "melting-batch"),
    melting_temp_diff = c(MELTING = "melting-batch"),
    self_dimerization = c(OligoArrayAux = "hybrid-min"),
    cross_dimerization = c(OligoArrayAux = "hybrid-min"),
    secondary_structure = c(ViennaRNA = "RNAfold"),
    primer_efficiency = c(OligoArrayAux = "hybrid-min"),
    annealing_DeltaG = c(OligoArrayAux = "hybrid-min")
  )
  tools <- unique(unlist(constraint_tools[required_constraints]))
  missing <- tools[!nzchar(Sys.which(unname(tools)))]
  if (length(missing)) {
    stop(
      sprintf(
        "Unavailable dependencies for required openPrimeR QC: %s",
        paste(
          paste(names(missing), unname(missing), sep = "="),
          collapse = ", "
        )
      ),
      call. = FALSE
    )
  }
  if ("hybrid-min" %in% unname(tools)) {
    status <- suppressWarnings(system2(
      Sys.which("hybrid-min"),
      c(
        "-n",
        "DNA",
        "-t",
        "50",
        "-T",
        "50",
        "-N",
        "0.05",
        "-E",
        "-q",
        "ACAGGTGCCCACTCCCAGGTGCAG",
        "CTGCACCTGGGAGTGGGCACCTGT"
      ),
      stdout = FALSE,
      stderr = FALSE
    ))
    if (!identical(status, 0L)) {
      stop(
        paste(
          "OligoArrayAux was found, but hybrid-min does not work.",
          "Check UNAFOLDDAT"
        ),
        call. = FALSE
      )
    }
  }
  invisible(tools)
}

load_openprimer_settings <- function(
  config = primer_qc_defaults(),
  buffer = primer3_buffer_parameters()
) {
  configure_openprimer_environment()
  if (!requireNamespace("openPrimeR", quietly = TRUE)) {
    stop("The openPrimeR R package is not installed", call. = FALSE)
  }
  profile <- system.file(
    "extdata",
    "settings",
    config$openprimer_profile,
    package = "openPrimeR"
  )
  if (!nzchar(profile)) {
    stop(
      sprintf("openPrimeR profile not found: %s", config$openprimer_profile),
      call. = FALSE
    )
  }
  settings <- openPrimeR::read_settings(profile)
  limits <- openPrimeR::constraints(settings)
  limits$gc_clamp <- c(min = 0, max = 3)
  settings <- openPrimeR::`constraints<-`(settings, limits)
  required <- unique(c(
    config$openprimer_critical_annealing,
    config$openprimer_critical_full
  ))
  active <- names(openPrimeR::constraints(settings))
  assert_openprimer_constraints(active, required)
  validate_openprimer_tools(c(required, "primer_efficiency"))

  coverage_constraints <- list(
    primer_efficiency = c(min = config$primer_efficiency_min)
  )
  settings <- openPrimeR::`cvg_constraints<-`(
    settings,
    coverage_constraints
  )
  options <- openPrimeR::conOptions(settings)
  options$allowed_mismatches <- config$max_mismatches
  settings <- openPrimeR::`conOptions<-`(settings, options)
  pcr <- openPrimeR::PCR(settings)
  pcr$Na_concentration <- 0
  pcr$K_concentration <- buffer[["monovalent_salt_mm"]] / 1000
  pcr$Mg_concentration <- buffer[["divalent_salt_mm"]] / 1000
  pcr$primer_concentration <- buffer[["dna_nm"]] * 1e-9
  settings <- openPrimeR::`PCR<-`(settings, pcr)
  list(
    settings = settings,
    active_constraints = active,
    required_constraints = required,
    profile = profile,
    pcr = pcr,
    unit_notes = c(
      monovalent_salt = "Primer3 mM -> openPrimeR mol/L (K)",
      divalent_salt = "Primer3 mM -> openPrimeR mol/L (Mg)",
      primer_dna = "Primer3 nM -> openPrimeR mol/L",
      dntp = "Primer3 dNTP has no openPrimeR PCR field"
    )
  )
}

make_openprimer_objects <- function(forward, reverse, template, id) {
  primer_path <- tempfile("2pac-openprimer-primers-", fileext = ".fasta")
  template_path <- tempfile("2pac-openprimer-template-", fileext = ".fasta")
  on.exit(unlink(c(primer_path, template_path), expand = FALSE), add = TRUE)
  writeXStringSet(
    DNAStringSet(setNames(c(forward, reverse), paste0(id, c("_fw", "_rev")))),
    primer_path
  )
  writeXStringSet(
    DNAStringSet(setNames(template, paste0(id, "_template"))),
    template_path
  )
  list(
    primers = openPrimeR::read_primers(primer_path),
    templates = openPrimeR::read_templates(
      template_path,
      fw.region = c(1L, nchar(template)),
      rev.region = c(1L, nchar(template))
    )
  )
}

openprimer_sequence_forms <- function(
  reaction,
  annealing_forward,
  annealing_reverse,
  full_forward,
  full_reverse
) {
  data.frame(
    reaction = rep(reaction, 2L),
    primer_id = c("forward", "reverse"),
    annealing_sequence = c(annealing_forward, annealing_reverse),
    full_oligo_sequence = c(full_forward, full_reverse),
    stringsAsFactors = FALSE
  )
}

with_openprimer_locale <- function(expression) {
  old_monetary_locale <- Sys.getlocale("LC_MONETARY")
  monetary_locale <- suppressWarnings(Sys.setlocale(
    "LC_MONETARY",
    "en_US.UTF-8"
  ))
  if (
    is.na(monetary_locale) || !nzchar(Sys.localeconv()[["mon_decimal_point"]])
  ) {
    stop(
      paste(
        "openPrimeR/MELTING requires a locale with a monetary decimal point;",
        "could not enable en_US.UTF-8"
      ),
      call. = FALSE
    )
  }
  on.exit(Sys.setlocale("LC_MONETARY", old_monetary_locale), add = TRUE)
  force(expression)
}

evaluate_openprimer_form <- function(
  forward,
  reverse,
  template_sequence,
  settings,
  active_constraints,
  identifier
) {
  objects <- make_openprimer_objects(
    forward,
    reverse,
    template_sequence,
    identifier
  )
  qc <- with_openprimer_locale(openPrimeR::check_constraints(
    objects$primers,
    objects$templates,
    settings,
    active.constraints = active_constraints
  ))
  qc_frame <- as.data.frame(qc, stringsAsFactors = FALSE)
  metrics <- data.frame(
    lapply(qc_frame, identity),
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
  passed <- isTRUE(metrics$constraints_passed[[1]])
  metrics$constraints_passed <- NULL
  score <- openPrimeR::score_primers(
    qc,
    settings,
    active.constraints = active_constraints
  )
  list(
    metrics = metrics,
    passed = passed,
    penalty = score$Penalty[[1]],
    active_constraints = active_constraints
  )
}

format_qc_number <- function(value) {
  format(signif(value, 6L), trim = TRUE, scientific = FALSE)
}

format_openprimer_failures <- function(metrics, failed, constraint_limits) {
  metric_specs <- list(
    primer_length = list(
      columns = c("primer_length_fw", "primer_length_rev"),
      unit = "nt"
    ),
    gc_ratio = list(
      columns = c("gc_ratio_fw", "gc_ratio_rev"),
      unit = "%",
      scale = 100
    ),
    gc_clamp = list(
      columns = c("gc_clamp_fw", "gc_clamp_rev"),
      unit = "nt"
    ),
    no_runs = list(
      columns = c("no_runs_fw", "no_runs_rev"),
      unit = "nt"
    ),
    no_repeats = list(
      columns = c("no_repeats_fw", "no_repeats_rev"),
      unit = ""
    ),
    melting_temp_range = list(
      columns = c("Tm_C_fw", "Tm_C_rev"),
      unit = "°C"
    ),
    melting_temp_diff = list(
      columns = "melting_temp_diff",
      unit = "°C"
    ),
    primer_coverage = list(
      columns = "Basic_primer_coverage",
      unit = ""
    ),
    primer_specificity = list(
      columns = "primer_specificity",
      unit = "%",
      scale = 100
    ),
    self_dimerization = list(
      columns = "Self_Dimer_DeltaG",
      unit = "kcal/mol"
    ),
    cross_dimerization = list(
      columns = "Cross_Dimer_DeltaG",
      unit = "kcal/mol"
    ),
    secondary_structure = list(
      columns = "Structure_deltaG",
      unit = "kcal/mol"
    )
  )
  vapply(
    failed,
    function(flag) {
      constraint <- sub("^EVAL_", "", flag)
      spec <- metric_specs[[constraint]]
      limits <- constraint_limits[[constraint]]
      if (is.null(spec) || is.null(limits)) {
        return(flag)
      }
      columns <- intersect(spec$columns, names(metrics))
      if (!length(columns)) {
        return(flag)
      }
      scale <- if (is.null(spec$scale)) 1 else spec$scale
      lower <- if ("min" %in% names(limits)) {
        as.numeric(limits[["min"]])
      } else {
        -Inf
      }
      upper <- if ("max" %in% names(limits)) {
        as.numeric(limits[["max"]])
      } else {
        Inf
      }
      values <- vapply(
        columns,
        function(column) {
          suppressWarnings(as.numeric(unlist(
            metrics[[column]],
            use.names = FALSE
          )[[1]]))
        },
        numeric(1)
      )
      violated <- is.finite(values) & (values < lower | values > upper)
      if (!any(violated)) {
        return(flag)
      }
      format_measure <- function(value) {
        paste0(
          format_qc_number(value * scale),
          if (nzchar(spec$unit)) paste0(" ", spec$unit) else ""
        )
      }
      threshold <- if (is.finite(lower) && is.finite(upper)) {
        paste0(format_qc_number(lower * scale), "–", format_measure(upper))
      } else if (is.finite(lower)) {
        paste0("≥ ", format_measure(lower))
      } else {
        paste0("≤ ", format_measure(upper))
      }
      details <- vapply(
        columns[violated],
        function(column) {
          sprintf(
            "%s=%s (%s)",
            column,
            format_measure(values[[column]]),
            threshold
          )
        },
        character(1)
      )
      label <- if (constraint == "gc_clamp") "high_gc_clamp" else flag
      sprintf("%s[%s]", label, paste(details, collapse = ", "))
    },
    character(1),
    USE.NAMES = FALSE
  )
}

combine_openprimer_form_results <- function(
  annealing_result,
  full_result,
  sequence_forms,
  loaded,
  config,
  reaction
) {
  annealing_metrics <- annealing_result$metrics
  full_metrics <- if (is.null(full_result)) {
    data.frame()
  } else {
    full_result$metrics
  }
  input_columns <- c(
    "Identifier",
    "ID",
    "Forward",
    "Reverse",
    "primer_length_fw",
    "primer_length_rev",
    "Direction",
    "Degeneracy_fw",
    "Degeneracy_rev",
    "Run"
  )
  if (ncol(full_metrics)) {
    full_metrics <- full_metrics[,
      setdiff(names(full_metrics), input_columns),
      drop = FALSE
    ]
    duplicate_columns <- intersect(
      names(full_metrics),
      names(annealing_metrics)
    )
    names(full_metrics)[names(full_metrics) %in% duplicate_columns] <- paste0(
      "full_",
      names(full_metrics)[names(full_metrics) %in% duplicate_columns]
    )
    metrics <- cbind(annealing_metrics, full_metrics)
  } else {
    metrics <- annealing_metrics
  }
  eval_columns <- grep("^EVAL_", names(metrics), value = TRUE)
  soft_eval <- intersect(
    paste0("EVAL_", config$openprimer_soft_constraints),
    eval_columns
  )
  dimer_values <- unlist(metrics[,
    intersect(
      c("Self_Dimer_DeltaG", "Cross_Dimer_DeltaG", "Structure_deltaG"),
      names(metrics)
    ),
    drop = FALSE
  ])
  dimer_values <- suppressWarnings(as.numeric(dimer_values))
  dimer_values <- dimer_values[is.finite(dimer_values)]
  evaluated_constraints <- c(
    annealing_result$active_constraints,
    if (!is.null(full_result)) full_result$active_constraints
  )
  metrics$reaction <- reaction
  metrics$annealing_forward <- sequence_forms$annealing_sequence[[1]]
  metrics$annealing_reverse <- sequence_forms$annealing_sequence[[2]]
  metrics$full_forward <- sequence_forms$full_oligo_sequence[[1]]
  metrics$full_reverse <- sequence_forms$full_oligo_sequence[[2]]
  metrics$annealing_constraints_passed <- annealing_result$passed
  metrics$full_constraints_passed <- !is.null(full_result) && full_result$passed
  metrics$constraints_passed <- annealing_result$passed &&
    !is.null(full_result) &&
    full_result$passed
  metrics$penalty <- annealing_result$penalty +
    if (is.null(full_result)) {
      0
    } else {
      full_result$penalty
    }
  metrics$openprimer_failed_soft_constraints <- if (length(soft_eval)) {
    sum(!unlist(metrics[1, soft_eval, drop = FALSE]))
  } else {
    0L
  }
  metrics$max_dimer_risk <- if (length(dimer_values)) {
    max(0, -min(dimer_values))
  } else {
    0
  }
  metrics$abs_tm_diff <- abs(metrics$melting_temp_diff[[1]])
  clamp_columns <- intersect(c("gc_clamp_fw", "gc_clamp_rev"), names(metrics))
  low_clamps <- clamp_columns[vapply(
    clamp_columns,
    function(column) {
      isTRUE(metrics[[column]][[1]] < 1)
    },
    logical(1)
  )]
  metrics$low_gc_clamp_count <- length(low_clamps)
  metrics$gc_clamp_warnings <- if (length(low_clamps)) {
    paste0(
      "low_gc_clamp[",
      paste(paste0(low_clamps, "=0 (<1)"), collapse = ", "),
      "]"
    )
  } else {
    ""
  }
  metrics$unavailable_constraints <- ""
  metrics$skipped_constraints <- paste(
    setdiff(loaded$active_constraints, evaluated_constraints),
    collapse = ","
  )
  failed <- eval_columns[!unlist(metrics[1, eval_columns, drop = FALSE])]
  failed_details <- format_openprimer_failures(
    metrics,
    failed,
    openPrimeR::constraints(loaded$settings)
  )
  list(
    passed = isTRUE(metrics$constraints_passed[[1]]),
    rejection_reason = if (isTRUE(metrics$constraints_passed[[1]])) {
      ""
    } else {
      paste0("openprimer_failed:", paste(failed_details, collapse = ","))
    },
    metrics = metrics,
    warnings = metrics$gc_clamp_warnings[[1]],
    low_gc_clamp_count = metrics$low_gc_clamp_count[[1]],
    penalty = metrics$penalty[[1]],
    failed_soft_constraints = metrics$openprimer_failed_soft_constraints[[1]],
    max_dimer_risk = metrics$max_dimer_risk[[1]],
    abs_tm_diff = metrics$abs_tm_diff[[1]],
    unavailable_constraints = character(),
    skipped_constraints = if (nzchar(metrics$skipped_constraints[[1]])) {
      strsplit(metrics$skipped_constraints[[1]], ",", fixed = TRUE)[[1]]
    } else {
      character()
    }
  )
}

evaluate_openprimer_pair <- function(
  annealing_forward,
  annealing_reverse,
  full_forward,
  full_reverse,
  template_sequence,
  config = primer_qc_defaults(),
  buffer = primer3_buffer_parameters(),
  loaded_settings = NULL,
  reaction = "reaction"
) {
  loaded <- loaded_settings %||% load_openprimer_settings(config, buffer)
  sequence_forms <- openprimer_sequence_forms(
    reaction,
    annealing_forward,
    annealing_reverse,
    full_forward,
    full_reverse
  )
  annealing_constraints <- unique(c(
    config$openprimer_critical_annealing,
    "primer_coverage"
  ))
  full_constraints <- config$openprimer_critical_full
  annealing_result <- evaluate_openprimer_form(
    annealing_forward,
    annealing_reverse,
    template_sequence,
    loaded$settings,
    annealing_constraints,
    paste0(reaction, "_annealing")
  )
  full_template <- paste0(
    full_forward,
    paste(rep("A", 20L), collapse = ""),
    as.character(reverseComplement(DNAString(full_reverse)))
  )
  full_result <- evaluate_openprimer_form(
    full_forward,
    full_reverse,
    full_template,
    loaded$settings,
    full_constraints,
    paste0(reaction, "_full")
  )
  combine_openprimer_form_results(
    annealing_result,
    full_result,
    sequence_forms,
    loaded,
    config,
    reaction
  )
}

unavailable_openprimer_result <- function(
  reaction,
  reason,
  abs_tm_diff = Inf,
  tm_source = "unavailable"
) {
  reason <- if (inherits(reason, "condition")) {
    conditionMessage(reason)
  } else {
    as.character(reason)
  }
  reason <- gsub("[\r\n\t]+", " ", reason)
  list(
    passed = FALSE,
    rejection_reason = paste0("openprimer_unavailable:", reason),
    metrics = data.frame(
      reaction = reaction,
      constraints_passed = FALSE,
      penalty = Inf,
      melting_temp_diff = abs_tm_diff,
      tm_source = tm_source,
      unavailable_constraints = reason,
      stringsAsFactors = FALSE
    ),
    penalty = Inf,
    failed_soft_constraints = 0L,
    max_dimer_risk = Inf,
    abs_tm_diff = abs_tm_diff,
    unavailable_constraints = reason,
    skipped_constraints = character()
  )
}

evaluate_filtering_policy <- function(
  specificity,
  openprimer,
  filtering_level,
  config = primer_qc_defaults()
) {
  mode <- filtering_level_name(filtering_level)
  expected_ok <- identical(as.integer(specificity$n_expected_products), 1L)
  high_risk_ok <- specificity$n_high_risk_offtarget_products == 0L
  tm_diff <- if (is.null(openprimer)) Inf else openprimer$abs_tm_diff
  tm_ok <- length(tm_diff) == 1L &&
    is.finite(tm_diff) &&
    tm_diff <= config$hard_max_tm_diff
  strict_passed <- isTRUE(specificity$passed) &&
    !is.null(openprimer) &&
    isTRUE(openprimer$passed)

  blocking_reasons <- switch(
    as.character(filtering_level),
    `1` = character(),
    `2` = if (!expected_ok) {
      paste0("expected_product_count=", specificity$n_expected_products)
    } else {
      character()
    },
    `3` = c(
      if (!expected_ok) {
        paste0("expected_product_count=", specificity$n_expected_products)
      },
      if (!high_risk_ok) {
        paste0(
          "high_risk_off_target_products=",
          specificity$n_high_risk_offtarget_products
        )
      },
      if (!tm_ok) {
        if (is.finite(tm_diff)) {
          paste0("tm_difference=", tm_diff, ">", config$hard_max_tm_diff)
        } else {
          "tm_difference_unavailable"
        }
      }
    )
  )
  warnings <- unique(c(
    if (!isTRUE(specificity$passed)) specificity$rejection_reason,
    if (specificity$n_high_risk_offtarget_products > 0L) {
      paste0(
        "high_risk_off_target_products=",
        specificity$n_high_risk_offtarget_products
      )
    },
    if (specificity$n_perfect_3p_offtarget_sites > 0L) {
      paste0(
        "perfect_3p_off_target_sites=",
        specificity$n_perfect_3p_offtarget_sites
      )
    },
    if (is.null(openprimer)) {
      "openprimer_not_evaluated"
    } else if (!isTRUE(openprimer$passed)) {
      openprimer$rejection_reason
    },
    if (!is.null(openprimer)) openprimer$warnings
  ))
  warnings <- warnings[!is.na(warnings) & nzchar(warnings)]
  list(
    filtering_level = as.integer(filtering_level),
    filtering_mode = mode,
    strict_passed = strict_passed,
    blocking_passed = !length(blocking_reasons),
    blocking_reasons = paste(blocking_reasons, collapse = ";"),
    warnings = paste(warnings, collapse = ";")
  )
}

select_best_primer_pair <- function(candidates) {
  required_gates <- c(
    "structure_passed",
    "blocking_passed"
  )
  missing_gates <- setdiff(
    c(required_gates, "strict_qc_passed"),
    names(candidates)
  )
  if (length(missing_gates)) {
    stop(
      sprintf(
        "Ranking table is missing hard gates: %s",
        paste(missing_gates, collapse = ", ")
      ),
      call. = FALSE
    )
  }
  rank_columns <- c(
    "n_expected_product_deviations",
    "n_high_risk_offtarget_products",
    "n_all_offtarget_products",
    "n_perfect_3p_offtarget_sites",
    "openprimer_failed_soft_constraints",
    "openprimer_penalty",
    "max_dimer_risk",
    "abs_tm_diff",
    "primer3_pair_penalty",
    "deleted_nt",
    "low_gc_clamp_count",
    "primer3_index"
  )
  for (column in setdiff(rank_columns, names(candidates))) {
    candidates[[column]] <- Inf
  }
  gate_values <- lapply(candidates[required_gates], function(value) {
    !is.na(value) & as.logical(value)
  })
  eligible <- Reduce(`&`, gate_values)
  strict <- eligible &
    !is.na(candidates$strict_qc_passed) &
    as.logical(candidates$strict_qc_passed)
  selection_pool <- if (any(strict)) strict else eligible
  candidates$selected <- FALSE
  candidates$fallback_selected <- FALSE
  gate_reasons <- apply(
    as.data.frame(gate_values),
    1L,
    function(status) {
      paste(
        sub("_passed$", "", required_gates[!status]),
        collapse = ","
      )
    }
  )
  if (!"rejection_reason" %in% names(candidates)) {
    candidates$rejection_reason <- ""
  }
  candidates$rejection_reason[!eligible] <- ifelse(
    nzchar(candidates$rejection_reason[!eligible]),
    candidates$rejection_reason[!eligible],
    paste0("hard_gate:", gate_reasons[!eligible])
  )
  if (!any(selection_pool)) {
    return(list(pair = NULL, ranking = candidates))
  }
  eligible_indices <- which(selection_pool)
  order_args <- lapply(
    candidates[eligible_indices, rank_columns, drop = FALSE],
    function(values) {
      values <- suppressWarnings(as.numeric(values))
      values[is.na(values)] <- Inf
      values
    }
  )
  selected_index <- eligible_indices[do.call(order, order_args)[[1]]]
  candidates$selected[[selected_index]] <- TRUE
  candidates$fallback_selected[[selected_index]] <- !strict[[selected_index]]
  candidates$rejection_reason[eligible & !selection_pool] <-
    "strict_qc_candidate_available"
  candidates$rejection_reason[selection_pool & !candidates$selected] <-
    "lower_deterministic_rank"
  list(
    pair = candidates[selected_index, , drop = FALSE],
    ranking = candidates
  )
}

remove_output_paths <- function(paths, recursive = FALSE) {
  if (unlink(paths, recursive = recursive, expand = FALSE) != 0L) {
    stop("Cannot remove previous output: ", paste(paths, collapse = ", "), call. = FALSE)
  }
}

output_layout <- function(output_dir) {
  list(
    wet_lab = file.path(output_dir, "WetLab"),
    tech_report = file.path(output_dir, "TechReport")
  )
}

target_folder <- function(genes) {
  paste0(tolower(gsub("[^A-Za-z0-9_.-]", "_", genes)), "_results")
}

check_target_directories <- function(layout, genes) {
  if (anyNA(genes) || any(grepl("[\t\r\n]", genes))) {
    stop("Target names must be present and cannot contain tabs or newlines", call. = FALSE)
  }
  folders <- target_folder(genes)
  duplicate <- anyDuplicated(folders)
  if (duplicate) {
    stop("Target directory collision: ", folders[duplicate], " for ",
         paste(genes[folders == folders[duplicate]], collapse = ", "), call. = FALSE)
  }
  # Older runs only stored the names in the most recent batch's strategy table.
  legacy <- file.path(layout$tech_report, "target_strategies.tsv")
  previous <- NULL
  for (i in seq_along(genes)) {
    paths <- file.path(c(layout$tech_report, layout$wet_lab), folders[i])
    marker <- file.path(paths[1], ".target-name")
    links <- Sys.readlink(c(paths, marker))
    if (any(!is.na(links) & nzchar(links))) {
      stop("Refusing a symbolic link in target directory: ", folders[i], call. = FALSE)
    }
    if (!any(file.exists(paths))) next
    if (file.exists(marker)) {
      owner <- readLines(marker, warn = FALSE)
    } else {
      if (is.null(previous) && file.exists(legacy)) {
        previous <- read.delim(legacy, colClasses = "character", na.strings = NULL,
                               quote = "", comment.char = "")$gene
      }
      owner <- if (length(previous)) previous[target_folder(previous) == folders[i]]
    }
    if (!identical(owner, genes[[i]])) {
      stop("Cannot verify target directory ownership for ", genes[[i]], ": ",
           folders[i], ". Use a new output directory.", call. = FALSE)
    }
  }
  invisible(folders)
}

write_run_parameters <- function(input, targets, path) {
  openprimer_key <- ".openprimer_settings"
  loaded_openprimer <- if (
    exists(
      openprimer_key,
      input$primer_qc_cache,
      inherits = FALSE
    )
  ) {
    get(openprimer_key, input$primer_qc_cache, inherits = FALSE)
  } else {
    NULL
  }
  openprimer_limits <- character()
  if (!is.null(loaded_openprimer)) {
    selected_limits <- openPrimeR::constraints(loaded_openprimer$settings)[
      loaded_openprimer$required_constraints
    ]
    openprimer_limits <- unlist(lapply(
      names(selected_limits),
      function(constraint) {
        setNames(
          selected_limits[[constraint]],
          paste0(
            "openprimer_constraint_",
            constraint,
            "_",
            names(selected_limits[[constraint]])
          )
        )
      }
    ))
  }
  parameters <- c(
    parallel_workers = input$parameters$threads,
    parallel_backend = foreach::getDoParName(),
    setNames(
      unlist(input$parameters$primer3_generation),
      primer3_option_names(names(input$parameters$primer3_generation))
    ),
    primer_qc_expected_coordinate_tolerance = input$parameters$primer_qc$expected_coordinate_tolerance,
    primer_qc_expected_size_tolerance = input$parameters$primer_qc$expected_size_tolerance,
    generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
    genome_file = input$genome_path,
    genome_annotation_file = input$annotation_path,
    annotation_format = input$annotation_format,
    target_plasmid_file = input$target_plasmid,
    ptarget_site1 = input$parameters$site1,
    ptarget_site2 = input$parameters$site2,
    ptarget_cassette_arc = input$parameters$ptarget_cassette_arc,
    ptarget_cassette_length_bp = input$parameters$ptarget_cassette_length,
    ptarget_original_n20 = input$parameters$ptarget_original_n20,
    ptarget_sgrna_scaffold = input$parameters$sgrna_scaffold,
    ptarget_sgrna_forward_annealing = input$parameters$sgrna_forward_annealing,
    ptarget_sgrna_reverse_annealing = input$parameters$sgrna_reverse_annealing,
    sgrna_reverse_overhang = input$parameters$sgrna_reverse_overhang,
    sgrna_product_overlap = input$parameters$sgrna_product_overlap,
    bridge_sequence = input$parameters$bridge_sequence,
    n20_mid_closeness_max = input$parameters$n20_mid_closeness_max,
    ptarget_sgrna_annealing_temp_c = input$parameters$sgrna_annealing_temp_c,
    cas_plasmid_file = if (is.null(input$cas_plasmid)) {
      NA_character_
    } else {
      input$cas_plasmid
    },
    cds_targets = paste(targets$gene[targets$class == "cds"], collapse = ","),
    ncrna_targets = paste(
      targets$gene[targets$class == "ncrna"],
      collapse = ","
    ),
    output_directory = input$output_dir,
    genome_index_directory = file.path(
      output_layout(input$output_dir)$tech_report,
      "genome_indexes"
    ),
    chopchop_script = input$tools$chopchop_script,
    chopchop_python = input$tools$chopchop_python,
    chopchop_config_snapshot = file.path(
      output_layout(input$output_dir)$tech_report,
      "chopchop_config.json"
    ),
    primer3_executable = input$tools$primer3,
    primer3_thermodynamic_parameters = input$tools$primer3_config,
    filtering_level = input$parameters$filtering_level,
    filtering_mode = filtering_level_name(input$parameters$filtering_level),
    n20_count = input$parameters$n20_mn,
    n20_strands = input$parameters$n20_strands,
    n20_offtarget_thresholds = paste(
      input$parameters$n20_offtarget,
      collapse = ","
    ),
    cds_frame_restriction = input$parameters$cds_fs,
    ncrna_frame_restriction = input$parameters$ncrna_fs,
    ncrna_neighbor_buffer = input$parameters$ncrna_neighbor_buffer,
    ncrna_max_n20_attempts = input$parameters$ncrna_max_n20_attempts,
    setNames(
      input$parameters$left_arm,
      paste0("left_arm_", names(input$parameters$left_arm), "_nt")
    ),
    setNames(
      input$parameters$right_arm,
      paste0("right_arm_", names(input$parameters$right_arm), "_nt")
    ),
    n20_arm_min_distance_nt = input$parameters$n20_arm_min_distance,
    setNames(
      input$parameters$primer3_buffer,
      paste0("primer3_buffer_", names(input$parameters$primer3_buffer))
    ),
    primer_qc_max_mismatches = input$parameters$primer_qc$max_mismatches,
    primer_qc_critical_3p_bases = input$parameters$primer_qc$critical_3p_bases,
    primer_qc_max_3p_mismatches = input$parameters$primer_qc$max_3p_mismatches,
    primer_qc_min_product_size = input$parameters$primer_qc$min_product_size,
    primer_qc_max_product_size = input$parameters$primer_qc$max_product_size,
    primer_qc_max_allowed_offtarget_products = input$parameters$primer_qc$max_allowed_offtarget_products,
    primer_qc_hard_max_tm_diff = input$parameters$primer_qc$hard_max_tm_diff,
    primer_qc_primer_efficiency_min = input$parameters$primer_qc$primer_efficiency_min,
    openprimer_profile = input$parameters$primer_qc$openprimer_profile,
    openprimer_active_constraints = if (is.null(loaded_openprimer)) {
      NA
    } else {
      paste(loaded_openprimer$active_constraints, collapse = ",")
    },
    openprimer_required_constraints = if (is.null(loaded_openprimer)) {
      NA
    } else {
      paste(loaded_openprimer$required_constraints, collapse = ",")
    },
    openprimer_load_error = if (
      exists(
        ".openprimer_load_error",
        input$primer_qc_cache,
        inherits = FALSE
      )
    ) {
      get(
        ".openprimer_load_error",
        input$primer_qc_cache,
        inherits = FALSE
      )
    } else {
      NA_character_
    },
    openprimer_limits,
    openprimer_version = tryCatch(
      as.character(utils::packageVersion("openPrimeR")),
      error = function(e) NA_character_
    ),
    decipher_version = tryCatch(
      as.character(utils::packageVersion("DECIPHER")),
      error = function(e) NA_character_
    ),
    biostrings_version = as.character(packageVersion("Biostrings")),
    melting_executable = Sys.which("melting-batch"),
    viennarna_executable = Sys.which("RNAfold"),
    oligoarrayaux_executable = Sys.which("hybrid-min")
  )
  write_tsv(
    data.frame(
      parameter = names(parameters),
      value = unname(as.character(parameters)),
      stringsAsFactors = FALSE
    ),
    path
  )
  invisible(path)
}

make_design_input <- function(cli) {
  project_tool <- function(path, default) {
    if (identical(path, default)) file.path(.dhole_project_dir, path) else path
  }
  # TODO: only a complete single-contig bacterial genome is supported for now.
  # Multi-contig FASTA/GFF input needs contig-aware sequence extraction.
  genome_set <- readDNAStringSet(cli$genome[[1]], nrec = 1)
  references <- make_specificity_references(
    cli$genome[[1]],
    cli$target_plasmid[[1]],
    if (length(cli$cas_plasmid)) cli$cas_plasmid[[1]] else NULL
  )
  target_records <- which(references$reference_type == "target_plasmid")
  if (length(target_records) != 1L) {
    stop(
      "Simulation requires exactly one pTarget record in FASTA",
      call. = FALSE
    )
  }
  ptarget <- inspect_sgrna_ptarget(
    references$sequence[[target_records[[1]]]],
    cli$site1,
    cli$site2,
    cli$ptarget_cassette_arc,
    cli$primer_qc$max_product_size,
    cli
  )
  input <- list(
    genome_path = cli$genome[[1]],
    annotation_path = cli$genome_annotation[[1]],
    annotation_format = cli$annotation_format[[1]],
    genome = genome_set[[1]],
    genome_contig = names(genome_set)[[1]],
    annotation = read_genome_annotation(
      cli$genome_annotation[[1]],
      cli$annotation_format[[1]]
    ),
    target_plasmid = cli$target_plasmid[[1]],
    target_plasmid_sequence = references$sequence[[target_records[[1]]]],
    target_plasmid_name = references$source_name[[target_records[[1]]]],
    cas_plasmid = if (length(cli$cas_plasmid)) cli$cas_plasmid[[1]] else NULL,
    output_dir = cli$output_dir[[1]],
    tools = list(
      chopchop_script = project_tool(
        cli$chopchop_script[[1]],
        "chopchop/chopchop.py"
      ),
      chopchop_python = cli$chopchop_python[[1]],
      primer3 = project_tool(cli$primer3[[1]], "primer3/src/primer3_core"),
      primer3_config = file.path(
        .dhole_project_dir,
        "primer3/src/primer3_config"
      )
    ),
    parameters = list(
      threads = cli$threads,
      primer3_generation = cli$primer3_generation,
      filtering_level = cli$filtering_level,
      n20_mn = cli$n20_mn,
      n20_strands = cli$n20_strands,
      n20_offtarget = cli$n20_offtarget,
      site1 = cli$site1,
      site2 = cli$site2,
      ptarget_cassette_arc = cli$ptarget_cassette_arc,
      ptarget_cassette_length = ptarget$pair$cassette_length,
      ptarget_original_n20 = ptarget$annealing$original_n20,
      sgrna_scaffold = ptarget$annealing$scaffold,
      sgrna_forward_annealing = ptarget$annealing$forward,
      sgrna_reverse_annealing = ptarget$annealing$reverse,
      sgrna_reverse_overhang = cli$sgrna_reverse_overhang,
      sgrna_product_overlap = cli$sgrna_product_overlap,
      bridge_sequence = cli$bridge_sequence,
      n20_mid_closeness_max = cli$n20_mid_closeness_max,
      sgrna_annealing_temp_c = cli$sgrna_annealing_temp_c,
      cds_fs = cli$cds_fs,
      ncrna_fs = cli$ncrna_fs,
      ncrna_neighbor_buffer = cli$ncrna_neighbor_buffer,
      ncrna_max_n20_attempts = cli$ncrna_max_n20_attempts,
      left_arm = cli$left_arm,
      right_arm = cli$right_arm,
      n20_arm_min_distance = cli$n20_arm_min_distance,
      primer3_buffer = cli$primer3_buffer,
      primer_qc = cli$primer_qc
    ),
    specificity_references = references,
    specificity_reference_digest = reference_digest(references),
    primer_qc_cache = new.env(parent = emptyenv())
  )
  genome_ids <- references$reference_id[
    references$reference_type == "genome" &
      references$source_name == input$genome_contig
  ]
  input$genome_reference_id <- if (length(genome_ids)) {
    genome_ids[[1]]
  } else {
    references$reference_id[references$reference_type == "genome"][[1]]
  }
  input
}

feature_record <- function(input, gene_name) {
  idx <- find_target_feature(input$annotation, gene_name)
  row <- input$annotation[idx, , drop = FALSE]
  contig <- as.character(row$seqid[[1]])
  candidates <- input$annotation
  if (!is.na(contig)) {
    candidates <- filter(candidates, seqid == contig)
  }
  previous_stop <- suppressWarnings(max(
    candidates$stop[candidates$stop < row$start[[1]]],
    na.rm = TRUE
  ))
  next_start <- suppressWarnings(min(
    candidates$start[candidates$start > row$stop[[1]]],
    na.rm = TRUE
  ))
  if (!is.finite(previous_stop)) {
    previous_stop <- 0L
  }
  if (!is.finite(next_start)) {
    next_start <- length(input$genome) + 1L
  }
  list(
    index = idx,
    annotation_type = row$type[[1]],
    query_name = gene_name,
    display_name = if (!is.na(row$gene[[1]]) && nzchar(row$gene[[1]])) {
      row$gene[[1]]
    } else {
      gene_name
    },
    contig = if (!is.na(contig)) contig else input$genome_contig,
    start = as.integer(row$start[[1]]),
    end = as.integer(row$stop[[1]]),
    strand = as.character(row$strand[[1]]),
    length = as.integer(row$stop[[1]] - row$start[[1]] + 1),
    left_bound = as.integer(previous_stop + 1L),
    right_bound = as.integer(next_start - 1L)
  )
}

ncrna_deletion_bounds <- function(input, feature) {
  annotation <- input$annotation
  buffer <- input$parameters$ncrna_neighbor_buffer %||% 20L
  others <- annotation[which(annotation$seqid == feature$contig &
    seq_len(nrow(annotation)) != feature$index), , drop = FALSE]
  # Contig/region containers are not neighboring genes.
  if ("type" %in% names(others)) {
    others <- others[!tolower(trimws(others$type)) %in% c("region", "chromosome", "contig"), , drop = FALSE]
  }
  label <- function(rows) {
    if (!nrow(rows)) return("contig edge")
    paste(paste0(ifelse(!is.na(rows$locus_tag) & nzchar(rows$locus_tag),
                       rows$locus_tag, rows$gene), ":", rows$start, "-", rows$stop), collapse = ";")
  }
  overlap <- others[which(others$start <= feature$end & others$stop >= feature$start), , drop = FALSE]
  left <- others[which(others$stop < feature$start), , drop = FALSE]
  right <- others[which(others$start > feature$end), , drop = FALSE]
  left <- left[which(left$stop == max(c(0L, left$stop))), , drop = FALSE]
  right <- right[which(right$start == min(c(length(input$genome) + 1L, right$start))), , drop = FALSE]
  lower <- if (nrow(left)) left$stop[[1]] + buffer + 1L else 1L
  upper <- if (nrow(right)) right$start[[1]] - buffer - 1L else length(input$genome)
  reason <- if (nrow(overlap)) {
    paste0("Full ncRNA deletion overlaps neighboring annotation: ", label(overlap))
  } else if (lower > feature$start || upper < feature$end) {
    sprintf("Full ncRNA deletion %d-%d cannot preserve neighbor buffer %d nt (allowed %d-%d; left %s; right %s)",
      feature$start, feature$end, buffer, lower, upper, label(left), label(right))
  } else ""
  list(start = lower, end = upper, buffer = buffer,
       left_neighbor = label(left), right_neighbor = label(right),
       overlapping_neighbors = if (nrow(overlap)) label(overlap) else "", reason = reason)
}

cut_interval <- function(feature, design_class, genome_length) {
  if (design_class == "ncrna") return(c(feature$start, feature$end))
  if (feature$length <= 500) {
    interval <- c(feature$start, feature$end)
  } else if (feature$length < 1500) {
    midpoint <- feature$start + feature$length %/% 2
    interval <- c(midpoint - 250, midpoint + 250)
  } else {
    flank <- floor((feature$end - feature$start) / 3)
    interval <- c(feature$start + flank, feature$end - flank)
  }
  interval <- pmax(1L, pmin(as.integer(interval), genome_length))
  interval
}

prepare_chopchop_assets <- function(input) {
  genome_name <- tools::file_path_sans_ext(basename(input$genome_path))
  index_dir <- file.path(
    output_layout(input$output_dir)$tech_report,
    "genome_indexes"
  )
  dir.create(index_dir, recursive = TRUE, showWarnings = FALSE)
  index_dir <- normalizePath(index_dir)
  two_bit <- file.path(index_dir, paste0(genome_name, ".2bit"))
  bowtie_prefix <- file.path(index_dir, genome_name)
  index_files <- c(
    two_bit,
    paste0(
      bowtie_prefix,
      c(
        ".1.ebwt",
        ".2.ebwt",
        ".3.ebwt",
        ".4.ebwt",
        ".rev.1.ebwt",
        ".rev.2.ebwt"
      )
    )
  )
  checksum_file <- paste0(bowtie_prefix, ".fasta.md5")
  checksum <- unname(tools::md5sum(input$genome_path))
  if (is.na(checksum)) {
    stop("Could not read FASTA for indexing", call. = FALSE)
  }
  marker <- c(checksum, paste0("bowtie=", BOWTIE_INDEX_VERSION))
  reusable <- file.exists(checksum_file) &&
    identical(readLines(checksum_file, warn = FALSE), marker) &&
    all(file.exists(index_files)) &&
    all(file.size(index_files) > 0L)
  if (!reusable) {
    # A marker is written only after both tools completed and every file exists.
    remove_output_paths(c(checksum_file, index_files))
    run_tool("faToTwoBit", c(input$genome_path, two_bit))
    run_tool("bowtie-build", c(input$genome_path, bowtie_prefix))
    if (!all(file.exists(index_files)) || any(file.size(index_files) == 0L)) {
      stop(
        "Genome indexing did not create a complete set of files",
        call. = FALSE
      )
    }
    writeLines(marker, checksum_file)
  }
  list(name = genome_name, directory = index_dir)
}

configure_chopchop <- function(input, genome_assets) {
  script_path <- normalizePath(input$tools$chopchop_script)
  chopchop_dir <- dirname(script_path)
  two_bit_to_fa <- Sys.which("twoBitToFa")
  bowtie <- Sys.which("bowtie")
  if (!nzchar(two_bit_to_fa) || !nzchar(bowtie)) {
    stop("twoBitToFa or bowtie not found in PATH", call. = FALSE)
  }
  config <- file.path(chopchop_dir, "config_local.json")
  writeLines(
    c(
      "{",
      "  \"PATH\": {",
      paste0("    \"PRIMER3\": \"", normalizePath(input$tools$primer3), "\","),
      paste0("    \"BOWTIE\": \"", bowtie, "\","),
      paste0("    \"TWOBITTOFA\": \"", two_bit_to_fa, "\","),
      paste0("    \"TWOBIT_INDEX_DIR\": \"", genome_assets$directory, "\","),
      paste0("    \"BOWTIE_INDEX_DIR\": \"", genome_assets$directory, "\","),
      paste0("    \"ISOFORMS_INDEX_DIR\": \"", genome_assets$directory, "\","),
      paste0("    \"ISOFORMS_MT_DIR\": \"", genome_assets$directory, "\","),
      paste0("    \"GENE_TABLE_INDEX_DIR\": \"", genome_assets$directory, "\""),
      "  },",
      "  \"THREADS\": 1",
      "}"
    ),
    config
  )
  invisible(config)
}

run_chopchop <- function(
  input,
  genome_name,
  feature,
  design_class,
  target_dir
) {
  interval <- cut_interval(feature, design_class, length(input$genome))
  if (design_class == "ncrna") {
    interval <- c(feature$deletion_bounds$start, feature$deletion_bounds$end)
  }
  target <- paste0(feature$contig, ":", interval[[1]], "-", interval[[2]])
  table_path <- file.path(target_dir, "n20_table.tsv")
  run_tool(
    input$tools$chopchop_python,
    c(
      input$tools$chopchop_script,
      "-Target",
      target,
      "-G",
      genome_name,
      "-M",
      "NGG",
      "-T",
      "1",
      "-g",
      "20",
      "-m",
      "3",
      "--padSize",
      "0",
      "-O",
      "50",
      "--scoringMethod",
      "DOENCH_2016",
      "-o",
      target_dir
    ),
    stdout = table_path,
    stderr = file.path(target_dir, "chopchop.stderr.log")
  )
  if (!file.exists(table_path) || file.size(table_path) == 0) {
    stop("ChopChop did not produce n20_table.tsv", call. = FALSE)
  }
  offtarget_files <- list.files(
    target_dir,
    pattern = "\\.offtargets$",
    full.names = TRUE
  )
  if (length(offtarget_files)) {
    offtarget_dir <- file.path(target_dir, "chopchop_offtargets")
    dir.create(offtarget_dir, showWarnings = FALSE)
    file.rename(
      offtarget_files,
      file.path(offtarget_dir, basename(offtarget_files))
    )
  }
  remove_output_paths(file.path(
    target_dir,
    c(
      "sequence.fa",
      "gene_file.fa",
      "output.sam",
      "bowtie.err",
      "twoBitToFa.err"
    )
  ))
  interval
}

filter_grnas <- function(
  table_path,
  feature,
  design_class,
  offtarget_thresholds,
  genome = NULL,
  n20_mid_closeness_max = 0.18
) {
  grnas <- read_tsv(table_path, show_col_types = FALSE) |>
    janitor::clean_names()
  required <- c(
    "genomic_location",
    "target_sequence",
    "strand",
    "self_complementarity"
  )
  missing <- setdiff(required, names(grnas))
  if (length(missing)) {
    stop(
      sprintf(
        "CHOPCHOP table is missing required columns: %s",
        paste(missing, collapse = ", ")
      ),
      call. = FALSE
    )
  }
  mm_columns <- grep("^mm[0-9]+$", names(grnas), value = TRUE)
  mm_columns <- mm_columns[order(as.integer(sub("^mm", "", mm_columns)))]
  if (length(offtarget_thresholds) > length(mm_columns)) {
    stop(
      sprintf(
        paste(
          "--n20-offtarget contains %d values,",
          "but CHOPCHOP returned only %d MM columns"
        ),
        length(offtarget_thresholds),
        length(mm_columns)
      ),
      call. = FALSE
    )
  }
  applied_mm_columns <- head(mm_columns, length(offtarget_thresholds))
  keep_offtarget <- rep(TRUE, nrow(grnas))
  for (i in seq_along(applied_mm_columns)) {
    values <- suppressWarnings(as.numeric(grnas[[applied_mm_columns[[i]]]]))
    keep_offtarget <- keep_offtarget &
      !is.na(values) &
      values <= offtarget_thresholds[[i]]
  }
  grnas <- grnas[keep_offtarget, , drop = FALSE] |>
    mutate(
      genomic_start = as.numeric(sub("^.*:", "", genomic_location)),
      genomic_end = genomic_start + 22L,
      n20_start = genomic_start + ifelse(strand == "-", 3L, 0L),
      n20_end = n20_start + 19L,
      pam_start = genomic_start + ifelse(strand == "-", 0L, 20L),
      pam_end = pam_start + 2L,
      mid_closeness = abs(
        (feature$start + feature$end) %/%
          2 -
          (n20_start + n20_end) %/% 2
      ) /
        feature$length
    ) |>
    filter(self_complementarity == 0)
  if (anyNA(grnas$genomic_start)) {
    stop(
      "Could not parse genomic_location in the CHOPCHOP table",
      call. = FALSE
    )
  }
  if (any(!grnas$strand %in% c("+", "-"))) {
    stop("Invalid N20 strand in the CHOPCHOP table", call. = FALSE)
  }
  if (!is.null(genome) && nrow(grnas)) {
    if (any(grnas$genomic_start < 1L | grnas$genomic_end > length(genome))) {
      stop("N20/PAM region extends beyond the genome", call. = FALSE)
    }
    matches <- vapply(
      seq_len(nrow(grnas)),
      function(i) {
        sequence <- genome[grnas$genomic_start[[i]]:grnas$genomic_end[[i]]]
        if (grnas$strand[[i]] == "-") {
          sequence <- reverseComplement(sequence)
        }
        identical(as.character(sequence), toupper(grnas$target_sequence[[i]]))
      },
      logical(1)
    )
    if (!all(matches)) {
      stop("CHOPCHOP N20/PAM sequence does not match the genome", call. = FALSE)
    }
  }
  if (design_class == "cds" && n20_mid_closeness_max > 0) {
    grnas <- filter(grnas, mid_closeness <= n20_mid_closeness_max)
  }
  arrange(grnas, mid_closeness)
}

prepare_grna_pool <- function(grnas, n20_mn, strand_mode) {
  if (strand_mode == "plus") {
    grnas <- filter(grnas, strand == "+")
  } else if (strand_mode == "minus") {
    grnas <- filter(grnas, strand == "-")
  }
  if (nrow(grnas) < n20_mn) {
    stop(
      sprintf(
        "Not enough suitable N20s: found %d, at least %d required",
        nrow(grnas),
        n20_mn
      ),
      call. = FALSE
    )
  }
  if (
    n20_mn > 1L &&
      strand_mode == "both" &&
      (!any(grnas$strand == "+") || !any(grnas$strand == "-"))
  ) {
    stop(
      "The both mode requires suitable N20s on the plus and minus strands",
      call. = FALSE
    )
  }
  grnas
}

visit_grna_sets <- function(grnas, n20_mn, strand_mode, visitor) {
  selected_indices <- integer(n20_mn)
  visit <- function(depth, first_index) {
    if (depth > n20_mn) {
      candidates <- grnas[selected_indices, , drop = FALSE]
      if (
        n20_mn > 1L &&
          strand_mode == "both" &&
          !all(c("+", "-") %in% candidates$strand)
      ) {
        return(NULL)
      }
      return(visitor(candidates))
    }
    remaining <- n20_mn - depth
    last_index <- nrow(grnas) - remaining
    for (index in seq.int(first_index, last_index)) {
      selected_indices[[depth]] <<- index
      result <- visit(depth + 1L, index + 1L)
      if (!is.null(result)) {
        return(result)
      }
    }
    NULL
  }
  visit(1L, 1L)
}

write_selected_grnas <- function(selected, feature, target_dir) {
  write_tsv(
    selected$table,
    file.path(target_dir, "selected_n20_table.tsv")
  )
  n20 <- DNAStringSet(substr(selected$table$target_sequence, 1, 20))
  names(n20) <- paste0(feature$display_name, "_n20_", seq_along(n20))
  writeXStringSet(n20, file.path(target_dir, "selected_n20.fasta"))
  invisible(selected)
}

write_primer3_settings <- function(
  path,
  left_length,
  right_length,
  buffer = primer3_buffer_parameters(),
  config = primer3_generation_defaults()
) {
  product <- round(c(
    min(left_length, right_length),
    max(left_length, right_length) * 1.5
  ))
  writeLines(
    c(
      "Primer3 File - http://primer3.org",
      "P3_FILE_TYPE=settings",
      "",
      "PRIMER_TASK=generic",
      "PRIMER_PICK_LEFT_PRIMER=1",
      "PRIMER_PICK_RIGHT_PRIMER=1",
      paste0("PRIMER_NUM_RETURN=", config$num_return),
      paste0("PRIMER_MIN_SIZE=", config$min_size),
      paste0("PRIMER_OPT_SIZE=", config$opt_size),
      paste0("PRIMER_MAX_SIZE=", config$max_size),
      paste0("PRIMER_MIN_TM=", config$min_tm),
      paste0("PRIMER_OPT_TM=", config$opt_tm),
      paste0("PRIMER_MAX_TM=", config$max_tm),
      paste0("PRIMER_SALT_MONOVALENT=", buffer[["monovalent_salt_mm"]]),
      paste0("PRIMER_SALT_DIVALENT=", buffer[["divalent_salt_mm"]]),
      paste0("PRIMER_DNTP_CONC=", buffer[["dntp_mm"]]),
      paste0("PRIMER_DNA_CONC=", buffer[["dna_nm"]]),
      paste0("PRIMER_PAIR_MAX_DIFF_TM=", config$max_tm_diff),
      paste0("PRIMER_MIN_GC=", config$min_gc),
      paste0("PRIMER_MAX_GC=", config$max_gc),
      paste0("PRIMER_GC_CLAMP=", config$gc_clamp),
      paste0("PRIMER_MAX_SELF_ANY=", config$max_self_any),
      paste0("PRIMER_MAX_SELF_END=", config$max_self_end),
      paste0("PRIMER_PAIR_MAX_COMPL_ANY=", config$pair_max_compl_any),
      paste0("PRIMER_PAIR_MAX_COMPL_END=", config$pair_max_compl_end),
      paste0("PRIMER_MAX_POLY_X=", config$max_poly_x),
      paste0("PRIMER_PRODUCT_SIZE_RANGE=", product[[1]], "-", product[[2]]),
      "PRIMER_EXPLAIN_FLAG=1",
      "PRIMER_FIRST_BASE_INDEX=1",
      "="
    ),
    path
  )
}

add_genome_positions <- function(left, right, arm, plus_strand) {
  if (plus_strand) {
    left <- mutate(
      left,
      genome_start = PRIMER_LEFT_pos + arm$left_start - 1,
      genome_end = PRIMER_RIGHT_pos + arm$left_start - 1
    )
    right <- mutate(
      right,
      genome_start = PRIMER_LEFT_pos + arm$right_start - 1,
      genome_end = PRIMER_RIGHT_pos + arm$right_start - 1
    )
  } else {
    left <- mutate(
      left,
      genome_start = arm$left_end - PRIMER_RIGHT_pos + 1,
      genome_end = arm$left_end - PRIMER_LEFT_pos + 1
    )
    right <- mutate(
      right,
      genome_start = arm$right_end - PRIMER_RIGHT_pos + 1,
      genome_end = arm$right_end - PRIMER_LEFT_pos + 1
    )
  }
  list(left = left, right = right)
}

structural_pair_candidates <- function(
  primers,
  plus_strand,
  feature,
  selected,
  minimum_n20_distance,
  restrict_frame_shift,
  design_class = "cds",
  expansion_budget = NULL
) {
  left <- primers$left
  right <- primers$right
  candidates <- list()
  if (!nrow(left) || !nrow(right)) {
    return(data.frame(
      left_index = integer(),
      right_index = integer(),
      deleted_nt = integer(),
      left_distance = integer(),
      right_distance = integer(),
      stringsAsFactors = FALSE
    ))
  }
  for (left_index in seq_len(nrow(left))) {
    right_indices <- seq_len(nrow(right))
    if (design_class == "ncrna" && !is.null(expansion_budget)) {
      deletion_length <- feature$length + expansion_budget
      right_indices <- if (plus_strand) {
        which(right$genome_start == left$genome_end[[left_index]] + deletion_length + 1L)
      } else {
        which(right$genome_end == left$genome_start[[left_index]] - deletion_length - 1L)
      }
    }
    for (right_index in right_indices) {
      if (plus_strand) {
        lower_boundary <- left$genome_end[[left_index]]
        upper_boundary <- right$genome_start[[right_index]]
      } else {
        lower_boundary <- right$genome_end[[right_index]]
        upper_boundary <- left$genome_start[[left_index]]
      }
      deleted_nt <- upper_boundary - lower_boundary - 1L
      left_distance <- selected$n20_range[[1]] - lower_boundary - 1L
      right_distance <- upper_boundary - selected$n20_range[[2]] - 1L
      geometry <- if (design_class == "ncrna") {
        lower_boundary + 1L <= feature$start && upper_boundary - 1L >= feature$end &&
          lower_boundary + 1L >= feature$deletion_bounds$start &&
          upper_boundary - 1L <= feature$deletion_bounds$end
      } else deleted_nt < feature$length
      eligible <- deleted_nt >= 0L && geometry &&
        left_distance >= minimum_n20_distance &&
        right_distance >= minimum_n20_distance &&
        (!restrict_frame_shift || deleted_nt %% 3L == 0L)
      if (eligible) {
        candidates[[length(candidates) + 1L]] <- data.frame(
          left_index = left_index,
          right_index = right_index,
          deleted_nt = deleted_nt,
          left_distance = left_distance,
          right_distance = right_distance,
          stringsAsFactors = FALSE
        )
      }
    }
  }
  if (!length(candidates)) {
    return(data.frame(
      left_index = integer(),
      right_index = integer(),
      deleted_nt = integer(),
      left_distance = integer(),
      right_distance = integer(),
      stringsAsFactors = FALSE
    ))
  }
  bind_rows(candidates)
}

choose_pair <- function(
  primers,
  plus_strand,
  feature,
  selected,
  minimum_n20_distance,
  restrict_frame_shift
) {
  left <- primers$left
  right <- primers$right
  candidates <- structural_pair_candidates(
    primers,
    plus_strand,
    feature,
    selected,
    minimum_n20_distance,
    restrict_frame_shift
  )
  if (!nrow(candidates)) {
    return(NULL)
  }
  selected_index <- order(
    candidates$deleted_nt,
    candidates$left_index,
    candidates$right_index
  )[[1]]
  candidate <- candidates[selected_index, , drop = FALSE]
  bind_rows(
    left[candidate$left_index[[1]], , drop = FALSE],
    right[candidate$right_index[[1]], , drop = FALSE]
  )
}

new_primer_qc_trace <- function() {
  trace <- new.env(parent = emptyenv())
  trace$binding_sites <- list()
  trace$amplicons <- list()
  trace$openprimer <- list()
  trace$ranking <- list()
  trace
}

append_primer_qc_trace <- function(
  trace,
  reaction,
  pair_id,
  specificity = NULL,
  openprimer = NULL,
  ranking = NULL
) {
  if (!is.null(specificity)) {
    sites <- specificity$binding_sites
    sites$reaction <- rep(reaction, nrow(sites))
    sites$pair_id <- rep(pair_id, nrow(sites))
    trace$binding_sites[[length(trace$binding_sites) + 1L]] <- sites
    amplicons <- specificity$amplicons
    amplicons$reaction <- rep(reaction, nrow(amplicons))
    amplicons$pair_id <- rep(pair_id, nrow(amplicons))
    trace$amplicons[[length(trace$amplicons) + 1L]] <- amplicons
  }
  if (!is.null(openprimer)) {
    metrics <- openprimer$metrics
    metrics$pair_id <- rep(pair_id, nrow(metrics))
    trace$openprimer[[length(trace$openprimer) + 1L]] <- metrics
  }
  if (!is.null(ranking)) {
    if (!"selected_for_attempt" %in% names(ranking)) {
      ranking$selected_for_attempt <- ranking$selected
    }
    trace$ranking[[length(trace$ranking) + 1L]] <- ranking
  }
  invisible(trace)
}

write_primer_qc_trace <- function(trace, target_dir) {
  bind_or_empty <- function(records, empty, label) {
    if (!length(records)) {
      return(empty)
    }
    tryCatch(
      bind_rows(records),
      error = function(e) {
        stop(
          sprintf(
            "Could not collect primer QC trace '%s': %s",
            label,
            e$message
          ),
          call. = FALSE
        )
      }
    )
  }
  sites <- bind_or_empty(
    trace$binding_sites,
    data.frame(
      reaction = character(),
      pair_id = character(),
      primer_id = character(),
      reference_id = character(),
      reference_type = character(),
      start = integer(),
      end = integer(),
      strand = character(),
      mismatches = integer(),
      mismatch_positions = character(),
      mismatches_3p = integer(),
      stringsAsFactors = FALSE
    ),
    "binding_sites"
  )
  site_columns <- c(
    "reaction",
    "pair_id",
    "primer_id",
    "reference_id",
    "reference_type",
    "start",
    "end",
    "strand",
    "mismatches",
    "mismatch_positions",
    "mismatches_3p",
    "passes_3p",
    "circular_wrap"
  )
  for (column in setdiff(site_columns, names(sites))) {
    sites[[column]] <- rep(NA, nrow(sites))
  }
  write_tsv(
    sites[, site_columns, drop = FALSE],
    file.path(target_dir, "primer_binding_sites.tsv")
  )

  amplicons <- bind_or_empty(
    trace$amplicons,
    data.frame(
      reaction = character(),
      pair_id = character(),
      reference_id = character(),
      start = integer(),
      end = integer(),
      product_size = integer(),
      intended = logical(),
      off_target = logical(),
      circular_wrap = logical(),
      rejection_reason = character(),
      stringsAsFactors = FALSE
    ),
    "amplicons"
  )
  amplicon_columns <- c(
    "reaction",
    "pair_id",
    "reference_id",
    "reference_type",
    "start",
    "end",
    "product_size",
    "intended",
    "off_target",
    "invalid_size",
    "circular_wrap",
    "in_match_probe_pair",
    "rejection_reason"
  )
  for (column in setdiff(amplicon_columns, names(amplicons))) {
    amplicons[[column]] <- rep(NA, nrow(amplicons))
  }
  write_tsv(
    amplicons[, amplicon_columns, drop = FALSE],
    file.path(target_dir, "primer_amplicons.tsv")
  )

  openprimer <- bind_or_empty(
    trace$openprimer,
    data.frame(
      reaction = character(),
      pair_id = character(),
      constraints_passed = logical(),
      penalty = numeric(),
      stringsAsFactors = FALSE
    ),
    "openprimer"
  )
  list_columns <- names(openprimer)[vapply(openprimer, is.list, logical(1))]
  for (column in list_columns) {
    openprimer[[column]] <- vapply(
      openprimer[[column]],
      function(value) paste(value, collapse = ","),
      character(1)
    )
  }
  text_columns <- names(openprimer)[vapply(
    openprimer,
    function(column) is.character(column) || is.factor(column),
    logical(1)
  )]
  for (column in text_columns) {
    openprimer[[column]] <- gsub(
      "[\r\n\t]+",
      " ",
      as.character(openprimer[[column]])
    )
  }
  write_tsv(
    openprimer,
    file.path(target_dir, "primer_openprimer_qc.tsv")
  )

  ranking <- bind_or_empty(
    trace$ranking,
    data.frame(
      pair_id = character(),
      reaction = character(),
      primer3_index = integer(),
      structure_passed = logical(),
      specificity_passed = logical(),
      openprimer_passed = logical(),
      selected = logical(),
      rejection_reason = character(),
      stringsAsFactors = FALSE
    ),
    "ranking"
  )
  write_tsv(ranking, file.path(target_dir, "primer_pair_ranking.tsv"))
  invisible(target_dir)
}

cached_pair_specificity <- function(input, forward, reverse, expected_product) {
  config <- input$parameters$primer_qc
  key <- paste0(
    "specificity:",
    digest::digest(list(
      input$specificity_reference_digest,
      toupper(forward),
      toupper(reverse),
      expected_product,
      config[c(
        "max_mismatches",
        "critical_3p_bases",
        "max_3p_mismatches",
        "min_product_size",
        "max_product_size",
        "max_allowed_offtarget_products",
        "expected_coordinate_tolerance",
        "expected_size_tolerance"
      )]
    ))
  )
  if (!exists(key, input$primer_qc_cache, inherits = FALSE)) {
    assign(
      key,
      evaluate_pair_specificity(
        forward,
        reverse,
        input$specificity_references,
        expected_product,
        config,
        input$primer_qc_cache,
        input$specificity_reference_digest
      ),
      input$primer_qc_cache
    )
  }
  get(key, input$primer_qc_cache, inherits = FALSE)
}

cached_openprimer_pair <- function(
  input,
  annealing_forward,
  annealing_reverse,
  full_forward,
  full_reverse,
  template_sequence,
  reaction
) {
  config <- input$parameters$primer_qc
  settings_key <- ".openprimer_settings"
  if (!exists(settings_key, input$primer_qc_cache, inherits = FALSE)) {
    if (
      exists(".openprimer_load_error", input$primer_qc_cache, inherits = FALSE)
    ) {
      stop(
        get(
          ".openprimer_load_error",
          input$primer_qc_cache,
          inherits = FALSE
        ),
        call. = FALSE
      )
    }
    loaded <- tryCatch(
      load_openprimer_settings(config, input$parameters$primer3_buffer),
      error = function(e) {
        stop(structure(
          list(
            message = conditionMessage(e),
            call = NULL,
            stage = "primer_qc",
            parent = e
          ),
          class = c("primer_qc_error", "error", "condition")
        ))
      }
    )
    assign(settings_key, loaded, input$primer_qc_cache)
  }
  loaded <- get(settings_key, input$primer_qc_cache, inherits = FALSE)
  sequence_forms <- openprimer_sequence_forms(
    reaction,
    annealing_forward,
    annealing_reverse,
    full_forward,
    full_reverse
  )
  annealing_constraints <- unique(c(
    config$openprimer_critical_annealing,
    "primer_coverage"
  ))
  annealing_key <- paste0(
    "openprimer_annealing:",
    digest::digest(list(
      toupper(c(annealing_forward, annealing_reverse, template_sequence)),
      annealing_constraints,
      input$parameters$primer3_buffer
    ))
  )
  if (!exists(annealing_key, input$primer_qc_cache, inherits = FALSE)) {
    assign(
      annealing_key,
      evaluate_openprimer_form(
        annealing_forward,
        annealing_reverse,
        template_sequence,
        loaded$settings,
        annealing_constraints,
        paste0(reaction, "_annealing")
      ),
      input$primer_qc_cache
    )
  }
  annealing_result <- get(
    annealing_key,
    input$primer_qc_cache,
    inherits = FALSE
  )
  full_constraints <- config$openprimer_critical_full
  full_key <- paste0(
    "openprimer_full:",
    digest::digest(list(
      toupper(c(full_forward, full_reverse)),
      full_constraints,
      input$parameters$primer3_buffer
    ))
  )
  if (!exists(full_key, input$primer_qc_cache, inherits = FALSE)) {
    full_template <- paste0(
      full_forward,
      paste(rep("A", 20L), collapse = ""),
      as.character(reverseComplement(DNAString(full_reverse)))
    )
    assign(
      full_key,
      evaluate_openprimer_form(
        full_forward,
        full_reverse,
        full_template,
        loaded$settings,
        full_constraints,
        paste0(reaction, "_full")
      ),
      input$primer_qc_cache
    )
  }
  full_result <- get(full_key, input$primer_qc_cache, inherits = FALSE)
  combine_openprimer_form_results(
    annealing_result,
    full_result,
    sequence_forms,
    loaded,
    config,
    reaction
  )
}

expected_product_from_primer3 <- function(input, primer_row) {
  size <- primer_row$genome_end[[1]] - primer_row$genome_start[[1]] + 1L
  list(
    reference_id = input$genome_reference_id,
    start = as.integer(primer_row$genome_start[[1]]),
    end = as.integer(primer_row$genome_end[[1]]),
    size = as.integer(size),
    allowed_products = 1L
  )
}

evaluate_candidate_reaction <- function(
  input,
  primer_row,
  full_forward,
  full_reverse,
  reaction,
  pair_id,
  trace
) {
  forward <- primer_row$PRIMER_LEFT_SEQUENCE[[1]]
  reverse <- primer_row$PRIMER_RIGHT_SEQUENCE[[1]]
  expected <- expected_product_from_primer3(input, primer_row)
  specificity <- cached_pair_specificity(input, forward, reverse, expected)
  append_primer_qc_trace(
    trace,
    reaction,
    pair_id,
    specificity = specificity
  )
  intended <- specificity$amplicons[
    specificity$amplicons$intended,
    ,
    drop = FALSE
  ]
  primer_tm <- suppressWarnings(as.numeric(c(
    primer_row$PRIMER_LEFT_TM[[1]],
    primer_row$PRIMER_RIGHT_TM[[1]]
  )))
  primer3_tm_diff <- if (length(primer_tm) == 2L && all(is.finite(primer_tm))) {
    abs(diff(primer_tm))
  } else {
    Inf
  }
  openprimer <- if (nrow(intended) == 1L && !is.na(intended$sequence[[1]])) {
    tryCatch(
      cached_openprimer_pair(
        input,
        forward,
        reverse,
        full_forward,
        full_reverse,
        intended$sequence[[1]],
        reaction
      ),
      error = function(e) {
        unavailable_openprimer_result(
          reaction,
          e,
          primer3_tm_diff,
          "Primer3 fallback"
        )
      }
    )
  } else {
    unavailable_openprimer_result(
      reaction,
      "expected product is unavailable or ambiguous",
      primer3_tm_diff,
      "Primer3 fallback"
    )
  }
  append_primer_qc_trace(
    trace,
    reaction,
    pair_id,
    openprimer = openprimer
  )
  policy <- evaluate_filtering_policy(
    specificity,
    openprimer,
    input$parameters$filtering_level,
    input$parameters$primer_qc
  )
  list(
    passed = policy$blocking_passed,
    specificity = specificity,
    openprimer = openprimer,
    policy = policy,
    rejection_reason = policy$blocking_reasons,
    risk_warnings = policy$warnings
  )
}

check_candidate_restriction_sites <- function(
  input,
  feature,
  selected,
  pair,
  bridge
) {
  parameters <- input$parameters
  arms <- vapply(
    seq_len(2L),
    function(i) {
      sequence <- input$genome[pair$genome_start[[i]]:pair$genome_end[[i]]]
      if (feature$strand == "-") {
        sequence <- reverseComplement(sequence)
      }
      as.character(sequence)
    },
    character(1)
  )
  model_edited_ptargets(
    input$target_plasmid_sequence,
    paste0(
      "ACG",
      parameters$site1,
      substr(selected$table$target_sequence, 1L, 20L),
      parameters$sgrna_scaffold,
      parameters$sgrna_product_overlap
    ),
    paste0(parameters$sgrna_product_overlap, arms[[1]], bridge),
    bridge,
    paste0(bridge, arms[[2]], parameters$site2, "CGT"),
    parameters$site1,
    parameters$site2,
    cassette_arc = parameters$ptarget_cassette_arc,
    sgrna_product_overlap = parameters$sgrna_product_overlap
  )
  ticks <- sort(c(pair$genome_start, pair$genome_end))
  check_genome_edit_restriction_sites(
    input$genome,
    ticks[[2]],
    ticks[[3]],
    if (feature$strand == "-") reverse_complement_string(bridge) else bridge,
    c(parameters$site1, parameters$site2)
  )
}

ncrna_arm_candidates <- function(input, feature, side, expansion, settings, target_dir) {
  limits <- input$parameters[[paste0(side, "_arm")]]
  lower_side <- (side == "left") == (feature$strand == "+")
  boundary <- if (lower_side) feature$start - expansion else feature$end + expansion
  start <- if (lower_side) max(1L, boundary - limits[["max"]]) else boundary + 1L
  end <- if (lower_side) boundary - 1L else min(length(input$genome), boundary + limits[["max"]])
  if (end - start + 1L < limits[["min"]]) return(data.frame())
  key <- paste("ncrna_primer3", feature$index, feature$strand, side, boundary, sep = ":")
  if (exists(key, input$primer_qc_cache, inherits = FALSE)) {
    return(get(key, input$primer_qc_cache, inherits = FALSE))
  }
  sequence <- input$genome[start:end]
  if (feature$strand == "-") sequence <- reverseComplement(sequence)
  config <- input$parameters$primer3_generation
  primers <- callPrimer3(as.character(sequence),
    paste0(limits[["min"]], "-", min(length(sequence), limits[["max"]])),
    c(config$min_tm, config$opt_tm, config$max_tm), Tm_diff = config$max_tm_diff,
    name = paste0(side, "_arm"), primer_num = config$num_return,
    primer3 = input$tools$primer3, thermo.param = input$tools$primer3_config,
    settings = settings, report = file.path(target_dir, paste0(side, "_arm_report.txt")),
    force_left_start = if (side == "right") 1L else NULL,
    force_right_start = if (side == "left") length(sequence) else NULL)
  if (nrow(primers)) {
    if (feature$strand == "+") {
      primers$genome_start <- start + primers$PRIMER_LEFT_pos - 1L
      primers$genome_end <- start + primers$PRIMER_RIGHT_pos - 1L
    } else {
      primers$genome_start <- end - primers$PRIMER_RIGHT_pos + 1L
      primers$genome_end <- end - primers$PRIMER_LEFT_pos + 1L
    }
  }
  assign(key, primers, input$primer_qc_cache)
  primers
}

design_homology_arms <- function(
  input,
  feature,
  selected,
  design_class,
  target_dir,
  trace = new_primer_qc_trace(),
  log_path = NULL,
  n20_attempt = 1L,
  validate_design = NULL
) {
  interval <- cut_interval(feature, design_class, length(input$genome))
  parameters <- input$parameters
  left_limits <- parameters$left_arm
  right_limits <- parameters$right_arm
  minimum_n20_distance <- parameters$n20_arm_min_distance
  restrict_frame_shift <- if (design_class == "cds") {
    parameters$cds_fs
  } else {
    parameters$ncrna_fs
  }
  settings <- file.path(target_dir, "primer3_settings.txt")
  write_primer3_settings(
    settings,
    left_limits[["max"]],
    right_limits[["max"]],
    buffer = input$parameters$primer3_buffer,
    config = input$parameters$primer3_generation
  )
  if (!file.exists(input$tools$primer3)) {
    stop("primer3_core not found", call. = FALSE)
  }

  is_ncrna <- design_class == "ncrna"
  if (is_ncrna) {
    bounds <- feature$deletion_bounds
    if (nzchar(bounds$reason)) stop(bounds$reason, call. = FALSE)
    if (is.null(input$primer_qc_cache)) input$primer_qc_cache <- new.env(parent = emptyenv())
    expansion_limits <- c(feature$start - bounds$start, bounds$end - feature$end)
    genomic_minimums <- if (feature$strand == "+") c(left_limits[["min"]], right_limits[["min"]]) else c(right_limits[["min"]], left_limits[["min"]])
    if (feature$start - 1L < genomic_minimums[[1]] ||
        length(input$genome) - feature$end < genomic_minimums[[2]]) {
      stop("Genome boundary prevents meeting the minimum arm length for full ncRNA deletion", call. = FALSE)
    }
    candidate_pool <- list(left = data.frame(), right = data.frame())
  }

  attempt <- 0L
  deferred_fallbacks <- list()
  repeat {
    attempt <- attempt + 1L
    if (is_ncrna) {
      budget <- attempt - 1L
      for (side in c("left", "right")) {
        lower_side <- (side == "left") == (feature$strand == "+")
        side_limit <- expansion_limits[[if (lower_side) 1L else 2L]]
        if (budget <= side_limit) {
          candidate_pool[[side]] <- bind_rows(candidate_pool[[side]],
            ncrna_arm_candidates(input, feature, side, budget, settings, target_dir))
        }
      }
      if (!is.null(log_path)) append_design_log(log_path, "ncrna_expansion", "TRY",
        sprintf("set=%d;total_budget=%d;left_window=%d-%d;right_window=%d-%d;left_limit=%s;right_limit=%s;left_candidates=%d;right_candidates=%d",
          n20_attempt, budget, max(bounds$start, feature$start - budget), feature$start,
          feature$end, min(bounds$end, feature$end + budget),
          budget >= expansion_limits[[1]], budget >= expansion_limits[[2]],
          nrow(candidate_pool$left), nrow(candidate_pool$right)))
      # Rebase retained candidates onto a common template for output and QC.
      left <- candidate_pool$left
      right <- candidate_pool$right
      if (nrow(left) && nrow(right)) {
        left_start <- min(left$genome_start); left_end <- max(left$genome_end)
        right_start <- min(right$genome_start); right_end <- max(right$genome_end)
        left_seq <- input$genome[left_start:left_end]
        right_seq <- input$genome[right_start:right_end]
        if (feature$strand == "-") {
          left_seq <- reverseComplement(left_seq); right_seq <- reverseComplement(right_seq)
        }
        rebase <- function(rows, start, end) {
          rows$PRIMER_LEFT_pos <- if (feature$strand == "+") rows$genome_start - start + 1L else end - rows$genome_end + 1L
          rows$PRIMER_RIGHT_pos <- if (feature$strand == "+") rows$genome_end - start + 1L else end - rows$genome_start + 1L
          rows
        }
        left <- rebase(left, left_start, left_end)
        right <- rebase(right, right_start, right_end)
      }
    } else {
      left_length <- min(
        left_limits[["opt"]] + attempt - 1L,
        left_limits[["max"]]
      )
      right_length <- min(
        right_limits[["opt"]] + attempt - 1L,
        right_limits[["max"]]
      )
      if (feature$strand == "+") {
        left_end <- interval[[1]] - 1L
        left_start <- max(1L, left_end - left_length + 1L)
        right_start <- interval[[2]] + 1L
        right_end <- min(
          length(input$genome),
          right_start + right_length - 1L
        )
        left_seq <- input$genome[left_start:left_end]
        right_seq <- input$genome[right_start:right_end]
      } else {
        right_end <- interval[[1]] - 1L
        left_start <- interval[[2]] + 1L
        left_end <- min(
          length(input$genome),
          left_start + left_length - 1L
        )
        right_start <- max(1L, right_end - right_length + 1L)
        left_seq <- complement(reverse(input$genome[left_start:left_end]))
        right_seq <- complement(reverse(input$genome[right_start:right_end]))
      }
      if (
        length(left_seq) < left_limits[["min"]] ||
          length(right_seq) < right_limits[["min"]]
      ) {
        stop(
          "Genome boundary prevents meeting the minimum arm length",
          call. = FALSE
        )
      }
      writeXStringSet(
        DNAStringSet(c(left_arm = left_seq, right_arm = right_seq)),
        file.path(target_dir, "homology_arms_before_primer_search.fasta")
      )
      primer3_config <- input$parameters$primer3_generation
      tm <- c(primer3_config$min_tm, primer3_config$opt_tm, primer3_config$max_tm)
      left <- callPrimer3(
        as.character(left_seq),
        paste0(left_limits[["min"]], "-", length(left_seq)),
        tm,
        Tm_diff = primer3_config$max_tm_diff,
        "left_arm",
        primer_num = primer3_config$num_return,
        primer3 = input$tools$primer3,
        thermo.param = input$tools$primer3_config,
        settings = settings,
        report = file.path(target_dir, "left_arm_report.txt")
      )
      right <- callPrimer3(
        as.character(right_seq),
        paste0(right_limits[["min"]], "-", length(right_seq)),
        tm,
        Tm_diff = primer3_config$max_tm_diff,
        "right_arm",
        primer_num = primer3_config$num_return,
        primer3 = input$tools$primer3,
        thermo.param = input$tools$primer3_config,
        settings = settings,
        report = file.path(target_dir, "right_arm_report.txt")
      )
    }
    if (
      is.data.frame(left) && nrow(left) && is.data.frame(right) && nrow(right)
    ) {
      arm <- list(
        left_start = left_start,
        left_end = left_end,
        right_start = right_start,
        right_end = right_end
      )
      positions <- add_genome_positions(left, right, arm, feature$strand == "+")
      combinations <- structural_pair_candidates(
        positions,
        feature$strand == "+",
        feature,
        selected,
        minimum_n20_distance,
        restrict_frame_shift,
        design_class,
        expansion_budget = if (is_ncrna) budget else NULL
      )
      ranking_rows <- list()
      if (nrow(combinations)) {
        combinations$bridge_mod <- combinations$deleted_nt %% 3L
        combinations$structure_passed <- vapply(
          seq_len(nrow(combinations)),
          function(i) {
            combination <- combinations[i, , drop = FALSE]
            pair <- bind_rows(
              positions$left[combination$left_index[[1]], , drop = FALSE],
              positions$right[combination$right_index[[1]], , drop = FALSE]
            )
            pair_arm_lengths <- pair$PRIMER_RIGHT_pos -
              pair$PRIMER_LEFT_pos +
              1L
            ticks <- sort(unlist(pair[, c("genome_start", "genome_end")]))
            pair_arm_lengths[[1]] >= left_limits[["min"]] &&
              pair_arm_lengths[[1]] <= left_limits[["max"]] &&
              pair_arm_lengths[[2]] >= right_limits[["min"]] &&
              pair_arm_lengths[[2]] <= right_limits[["max"]] &&
              (is_ncrna || (ticks[[2]] >= feature$start && ticks[[3]] <= feature$end))
          },
          logical(1)
        )
        restriction_reasons <- vapply(
          seq_len(nrow(combinations)),
          function(i) {
            if (!combinations$structure_passed[[i]]) {
              return("")
            }
            pair <- bind_rows(
              positions$left[combinations$left_index[[i]], , drop = FALSE],
              positions$right[combinations$right_index[[i]], , drop = FALSE]
            )
            bridge <- design_bridge(
              design_class,
              combinations$deleted_nt[[i]],
              parameters$bridge_sequence
            )
            tryCatch(
              {
                check_candidate_restriction_sites(
                  input,
                  feature,
                  selected,
                  pair,
                  bridge
                )
                ""
              },
              restriction_site_error = conditionMessage
            )
          },
          character(1)
        )
        combinations$structure_passed <- combinations$structure_passed &
          !nzchar(restriction_reasons)
        reaction_results <- new.env(parent = emptyenv())
        evaluate_physical_pair <- function(side, primer_index, bridge_mod) {
          key <- paste(side, primer_index, bridge_mod, sep = ":")
          if (exists(key, reaction_results, inherits = FALSE)) {
            return(invisible(NULL))
          }
          primer_row <- positions[[side]][primer_index, , drop = FALSE]
          bridge <- design_bridge(
            design_class,
            bridge_mod,
            input$parameters$bridge_sequence
          )
          reaction <- if (side == "left") "LF_LR" else "RF_RR"
          physical_pair_id <- sprintf(
            "n20_%03d_attempt_%03d_%s_%02d_B%d",
            n20_attempt,
            attempt,
            reaction,
            primer_index,
            bridge_mod
          )
          if (!is.null(log_path)) {
            append_design_log(
              log_path,
              "primer_qc",
              "TRY",
              sprintf("pair_id=%s;reaction=%s", physical_pair_id, reaction)
            )
          }
          full_primers <- homology_primer_pair(
            primer_row,
            side,
            bridge,
            input$parameters$site2,
            input$parameters$sgrna_product_overlap
          )
          result <- evaluate_candidate_reaction(
            input,
            primer_row,
            full_primers[[1]],
            full_primers[[2]],
            reaction,
            physical_pair_id,
            trace
          )
          assign(
            key,
            list(result = result, pair_id = physical_pair_id),
            reaction_results
          )
          invisible(NULL)
        }
        eligible <- combinations[combinations$structure_passed, , drop = FALSE]
        if (nrow(eligible)) {
          left_physical <- unique(eligible[, c("left_index", "bridge_mod")])
          right_physical <- unique(eligible[, c("right_index", "bridge_mod")])
          for (i in seq_len(nrow(left_physical))) {
            evaluate_physical_pair(
              "left",
              left_physical$left_index[[i]],
              left_physical$bridge_mod[[i]]
            )
          }
          for (i in seq_len(nrow(right_physical))) {
            evaluate_physical_pair(
              "right",
              right_physical$right_index[[i]],
              right_physical$bridge_mod[[i]]
            )
          }
        }
        for (combination_index in seq_len(nrow(combinations))) {
          combination <- combinations[combination_index, , drop = FALSE]
          left_row <- positions$left[
            combination$left_index[[1]],
            ,
            drop = FALSE
          ]
          right_row <- positions$right[
            combination$right_index[[1]],
            ,
            drop = FALSE
          ]
          pair <- bind_rows(left_row, right_row)
          structure_passed <- combinations$structure_passed[[combination_index]]
          pair_id <- sprintf(
            "n20_%03d_attempt_%03d_L%02d_R%02d",
            n20_attempt,
            attempt,
            combination$left_index[[1]],
            combination$right_index[[1]]
          )
          left_result <- NULL
          right_result <- NULL
          left_pair_id <- NA_character_
          right_pair_id <- NA_character_
          rejection_reason <- ""
          if (structure_passed) {
            bridge_mod <- combination$bridge_mod[[1]]
            left_evaluation <- get(
              paste("left", combination$left_index[[1]], bridge_mod, sep = ":"),
              reaction_results,
              inherits = FALSE
            )
            right_evaluation <- get(
              paste(
                "right",
                combination$right_index[[1]],
                bridge_mod,
                sep = ":"
              ),
              reaction_results,
              inherits = FALSE
            )
            left_result <- left_evaluation$result
            right_result <- right_evaluation$result
            left_pair_id <- left_evaluation$pair_id
            right_pair_id <- right_evaluation$pair_id
            rejection_reason <- paste(
              c(
                if (!left_result$passed) {
                  paste0("LF_LR:", left_result$rejection_reason)
                },
                if (!right_result$passed) {
                  paste0("RF_RR:", right_result$rejection_reason)
                }
              ),
              collapse = ";"
            )
          } else {
            rejection_reason <- if (
              nzchar(restriction_reasons[[combination_index]])
            ) {
              restriction_reasons[[combination_index]]
            } else {
              "structural_constraints"
            }
          }
          specificity_results <- Filter(
            Negate(is.null),
            list(
              if (!is.null(left_result)) left_result$specificity else NULL,
              if (!is.null(right_result)) right_result$specificity else NULL
            )
          )
          openprimer_results <- Filter(
            Negate(is.null),
            list(
              if (!is.null(left_result)) left_result$openprimer else NULL,
              if (!is.null(right_result)) right_result$openprimer else NULL
            )
          )
          policy_results <- Filter(
            Negate(is.null),
            list(
              if (!is.null(left_result)) left_result$policy else NULL,
              if (!is.null(right_result)) right_result$policy else NULL
            )
          )
          risk_warnings <- paste(
            c(
              if (!is.null(left_result) && nzchar(left_result$risk_warnings)) {
                paste0("LF_LR:", left_result$risk_warnings)
              },
              if (
                !is.null(right_result) && nzchar(right_result$risk_warnings)
              ) {
                paste0("RF_RR:", right_result$risk_warnings)
              }
            ),
            collapse = ";"
          )
          primer3_penalties <- suppressWarnings(as.numeric(c(
            if ("PRIMER_PAIR_PENALTY" %in% names(left_row)) {
              left_row$PRIMER_PAIR_PENALTY[[1]]
            } else {
              Inf
            },
            if ("PRIMER_PAIR_PENALTY" %in% names(right_row)) {
              right_row$PRIMER_PAIR_PENALTY[[1]]
            } else {
              Inf
            }
          )))
          ranking_rows[[length(ranking_rows) + 1L]] <- data.frame(
            pair_id = pair_id,
            reaction = "homology_arms",
            primer3_index = (attempt - 1L) * 100L + combination_index,
            left_primer3_index = combination$left_index[[1]],
            right_primer3_index = combination$right_index[[1]],
            left_pair_id = left_pair_id,
            right_pair_id = right_pair_id,
            filtering_level = input$parameters$filtering_level,
            filtering_mode = filtering_level_name(
              input$parameters$filtering_level
            ),
            structure_passed = structure_passed,
            specificity_passed = length(specificity_results) == 2L &&
              all(vapply(specificity_results, `[[`, logical(1), "passed")),
            openprimer_passed = length(openprimer_results) == 2L &&
              all(vapply(openprimer_results, `[[`, logical(1), "passed")),
            strict_qc_passed = length(policy_results) == 2L &&
              all(vapply(policy_results, `[[`, logical(1), "strict_passed")),
            blocking_passed = length(policy_results) == 2L &&
              all(vapply(policy_results, `[[`, logical(1), "blocking_passed")),
            n_expected_product_deviations = sum(abs(
              vapply(
                specificity_results,
                `[[`,
                numeric(1),
                "n_expected_products"
              ) -
                1L
            )),
            n_high_risk_offtarget_products = sum(vapply(
              specificity_results,
              `[[`,
              numeric(1),
              "n_high_risk_offtarget_products"
            )),
            n_all_offtarget_products = sum(vapply(
              specificity_results,
              `[[`,
              numeric(1),
              "n_all_offtarget_products"
            )),
            n_perfect_3p_offtarget_sites = sum(vapply(
              specificity_results,
              `[[`,
              numeric(1),
              "n_perfect_3p_offtarget_sites"
            )),
            openprimer_failed_soft_constraints = sum(vapply(
              openprimer_results,
              `[[`,
              numeric(1),
              "failed_soft_constraints"
            )),
            openprimer_penalty = sum(vapply(
              openprimer_results,
              `[[`,
              numeric(1),
              "penalty"
            )),
            low_gc_clamp_count = sum(vapply(
              openprimer_results,
              function(result) result$low_gc_clamp_count %||% Inf,
              numeric(1)
            )),
            max_dimer_risk = if (length(openprimer_results)) {
              max(vapply(
                openprimer_results,
                `[[`,
                numeric(1),
                "max_dimer_risk"
              ))
            } else {
              Inf
            },
            abs_tm_diff = if (length(openprimer_results)) {
              max(vapply(
                openprimer_results,
                `[[`,
                numeric(1),
                "abs_tm_diff"
              ))
            } else {
              Inf
            },
            primer3_pair_penalty = sum(primer3_penalties),
            deleted_nt = combination$deleted_nt[[1]],
            risk_warnings = risk_warnings,
            rejection_reason = rejection_reason,
            stringsAsFactors = FALSE
          )
        }
      }
      if (length(ranking_rows)) {
        remaining_ranking <- bind_rows(ranking_rows)
        repeat {
          selection <- select_best_primer_pair(remaining_ranking)
          deferred <- !is_ncrna && input$parameters$filtering_level > 1L &&
            !is.null(selection$pair) &&
            isTRUE(selection$pair$fallback_selected[[1]])
          trace_ranking <- selection$ranking
          if (deferred) {
            trace_ranking$selected_for_attempt <- trace_ranking$selected
            provisional <- trace_ranking$selected
            trace_ranking$selected[provisional] <- FALSE
            trace_ranking$rejection_reason[provisional] <-
              "deferred_fallback_candidate"
          }
          append_primer_qc_trace(
            trace,
            "homology_arms",
            paste0("n20_", n20_attempt, "_attempt_", attempt),
            ranking = trace_ranking
          )
          trace_index <- length(trace$ranking)
          if (!is.null(log_path)) {
            for (i in seq_len(nrow(selection$ranking))) {
              candidate <- selection$ranking[i, , drop = FALSE]
              status <- if (candidate$selected[[1]] && deferred) {
                "DEFERRED"
              } else if (candidate$selected[[1]]) {
                "OK"
              } else {
                "REJECTED"
              }
              append_design_log(
                log_path,
                "primer_qc",
                status,
                sprintf(
                  "pair_id=%s;reason=%s",
                  candidate$pair_id[[1]],
                  if (
                    candidate$selected[[1]] &&
                      isTRUE(candidate$fallback_selected[[1]])
                  ) {
                    candidate$risk_warnings[[1]]
                  } else {
                    candidate$rejection_reason[[1]]
                  }
                )
              )
            }
          }
          if (!is.null(selection$pair)) {
            selected_rank <- selection$pair
            pair <- bind_rows(
              positions$left[
                selected_rank$left_primer3_index[[1]],
                ,
                drop = FALSE
              ],
              positions$right[
                selected_rank$right_primer3_index[[1]],
                ,
                drop = FALSE
              ]
            )
            ticks <- sort(unlist(pair[, c("genome_start", "genome_end")]))
            position_table <- bind_rows(positions$left, positions$right)
            design <- list(
              pair = pair,
              left = left_seq,
              right = right_seq,
              arm = arm,
              ticks = ticks,
              selected_pair_id = selected_rank$pair_id[[1]],
              primer_qc_trace = trace
            )
            if (!deferred) {
              if (!is.null(validate_design)) {
                outputs <- validate_design(design)
                if (is.null(outputs)) {
                  failed <- trace$ranking[[trace_index]]$pair_id == design$selected_pair_id
                  trace$ranking[[trace_index]]$selected[failed] <- FALSE
                  trace$ranking[[trace_index]]$rejection_reason[failed] <- "design_outputs_failed"
                  remaining_ranking <- remaining_ranking[remaining_ranking$pair_id != design$selected_pair_id, , drop = FALSE]
                  if (nrow(remaining_ranking)) next
                  break
                }
                design$validated_outputs <- outputs
              }
              write_tsv(
                position_table,
                file.path(target_dir, "primer3_table.tsv")
              )
              if (is_ncrna) writeXStringSet(DNAStringSet(c(left_arm = left_seq, right_arm = right_seq)),
                file.path(target_dir, "homology_arms_before_primer_search.fasta"))
              return(design)
            }
            design$ranking <- selected_rank
            design$positions <- position_table
            design$primer3_reports <- lapply(
              c("left_arm_report.txt", "right_arm_report.txt"),
              function(report_name) {
                report_path <- file.path(target_dir, report_name)
                if (file.exists(report_path)) {
                  readLines(report_path, warn = FALSE)
                } else {
                  character()
                }
              }
            )
            design$trace_index <- trace_index
            deferred_fallbacks[[length(deferred_fallbacks) + 1L]] <- design
          }
          break
        }
      }
    }
    if (is_ncrna) {
      if (budget >= sum(expansion_limits)) break
      next
    }
    interval <- interval + c(1L, -1L)
    # Primer3 can trim the templates; enforce N20 distances on actual products.
    if (diff(interval) + 1 < feature$length * .3) {
      break
    }
  }
  if (length(deferred_fallbacks)) {
    fallback_ranking <- bind_rows(lapply(
      deferred_fallbacks,
      `[[`,
      "ranking"
    ))
    final_selection <- select_best_primer_pair(fallback_ranking)$pair
    selected_id <- final_selection$pair_id[[1]]
    fallback_index <- which(vapply(
      deferred_fallbacks,
      function(candidate) identical(candidate$selected_pair_id, selected_id),
      logical(1)
    ))[[1]]
    design <- deferred_fallbacks[[fallback_index]]
    trace_ranking <- trace$ranking[[design$trace_index]]
    selected_row <- trace_ranking$pair_id == selected_id
    trace_ranking$selected[selected_row] <- TRUE
    trace_ranking$rejection_reason[selected_row] <- ""
    trace$ranking[[design$trace_index]] <- trace_ranking
    if (!is.null(log_path)) {
      append_design_log(
        log_path,
        "primer_qc",
        "OK",
        sprintf(
          "pair_id=%s;reason=%s",
          selected_id,
          design$ranking$risk_warnings[[1]]
        )
      )
    }
    write_tsv(design$positions, file.path(target_dir, "primer3_table.tsv"))
    writeXStringSet(
      DNAStringSet(c(left_arm = design$left, right_arm = design$right)),
      file.path(target_dir, "homology_arms_before_primer_search.fasta")
    )
    for (i in seq_along(design$primer3_reports)) {
      if (length(design$primer3_reports[[i]])) {
        writeLines(
          design$primer3_reports[[i]],
          file.path(
            target_dir,
            c("left_arm_report.txt", "right_arm_report.txt")[[i]]
          )
        )
      }
    }
    design$ranking <- NULL
    design$positions <- NULL
    design$primer3_reports <- NULL
    design$trace_index <- NULL
    return(design)
  }
  NULL
}

calculate_screening_product_sizes <- function(
  screening,
  original_genome,
  edited_genome
) {
  reference_size <- if ("PRIMER_PAIR_PRODUCT_SIZE" %in% names(screening)) {
    suppressWarnings(as.integer(screening$PRIMER_PAIR_PRODUCT_SIZE[[1]]))
  } else {
    as.integer(
      screening$genome_end[[1]] - screening$genome_start[[1]] + 1L
    )
  }
  edited_genome_size <- if (inherits(edited_genome, "XStringSet")) {
    width(edited_genome)[[1]]
  } else {
    length(edited_genome)
  }
  edited_size <- reference_size + edited_genome_size - length(original_genome)
  if (
    length(reference_size) != 1L ||
      is.na(reference_size) ||
      reference_size < 1L ||
      length(edited_size) != 1L ||
      is.na(edited_size) ||
      edited_size < 1L
  ) {
    stop("Could not calculate screening PCR product sizes", call. = FALSE)
  }
  c(
    unsuccessful_insertion_bp = reference_size,
    successful_insertion_bp = as.integer(edited_size)
  )
}

calculate_n20_arm_distances <- function(selected, arm_ticks, target_strand) {
  required <- c("target_sequence", "strand", "n20_start", "n20_end")
  if (
    !all(required %in% names(selected)) ||
      length(arm_ticks) != 4L ||
      !target_strand %in% c("+", "-")
  ) {
    stop("Could not calculate N20 distances to homology arms", call. = FALSE)
  }
  left_boundary <- sort(arm_ticks)[[2]]
  right_boundary <- sort(arm_ticks)[[3]]
  genomic_left <- selected$n20_start - left_boundary - 1L
  genomic_right <- right_boundary - selected$n20_end - 1L
  distances <- data.frame(
    name = paste0("N20_", seq_len(nrow(selected))),
    sequence = substr(selected$target_sequence, 1L, 20L),
    strand = selected$strand,
    genomic_coordinates = paste0(selected$n20_start, "-", selected$n20_end),
    left_arm_distance_bp = if (target_strand == "+") {
      genomic_left
    } else {
      genomic_right
    },
    right_arm_distance_bp = if (target_strand == "+") {
      genomic_right
    } else {
      genomic_left
    },
    stringsAsFactors = FALSE
  )
  if (
    !nrow(distances) ||
      anyNA(distances) ||
      any(
        distances$left_arm_distance_bp < 0L |
          distances$right_arm_distance_bp < 0L
      )
  ) {
    stop("N20 lies outside the gap between homology arms", call. = FALSE)
  }
  distances
}

format_openprimer_report_metrics <- function(metrics) {
  labels <- c(
    constraints_passed = "All required constraints passed",
    primer_length_fw = "Forward primer length, nt",
    primer_length_rev = "Reverse primer length, nt",
    gc_ratio_fw = "Forward primer GC content, %",
    gc_ratio_rev = "Reverse primer GC content, %",
    gc_clamp_fw = "Forward primer GC clamp, nt",
    gc_clamp_rev = "Reverse primer GC clamp, nt",
    no_runs_fw = "Longest forward homopolymer run, nt",
    no_runs_rev = "Longest reverse homopolymer run, nt",
    no_repeats_fw = "Maximum forward repeat count",
    no_repeats_rev = "Maximum reverse repeat count",
    Tm_C_fw = "Forward Tm from openPrimeR, °C",
    Tm_C_rev = "Reverse Tm from openPrimeR, °C",
    melting_temp_diff = "Primer pair Tm difference, °C",
    tm_source = "Tm difference source",
    Basic_primer_coverage = "Number of covered target templates",
    Basic_Coverage_Ratio = "Covered target templates, %",
    primer_specificity = "Primer specificity, %",
    primer_efficiency = "Primer efficiency",
    mean_primer_efficiency = "Mean primer efficiency",
    Self_Dimer_DeltaG = "Worst self-dimer ΔG, kcal/mol",
    Cross_Dimer_DeltaG = "Worst cross-dimer ΔG, kcal/mol",
    Structure_deltaG_fw = "Forward secondary structure ΔG, kcal/mol",
    Structure_deltaG_rev = "Reverse secondary structure ΔG, kcal/mol",
    Structure_deltaG = "Worst secondary structure ΔG, kcal/mol",
    penalty = "Total openPrimeR penalty",
    unavailable_constraints = "Unavailable openPrimeR checks",
    EVAL_primer_length = "Primer length check",
    EVAL_gc_ratio = "GC content check",
    EVAL_gc_clamp = "GC clamp check",
    EVAL_no_runs = "Homopolymer run check",
    EVAL_no_repeats = "Repeat check",
    EVAL_melting_temp_range = "Tm range check",
    EVAL_melting_temp_diff = "Tm difference check",
    EVAL_primer_coverage = "Template coverage check",
    EVAL_primer_efficiency = "Primer efficiency check",
    EVAL_primer_specificity = "Primer specificity check",
    EVAL_self_dimerization = "Self-dimer check",
    EVAL_cross_dimerization = "Cross-dimer check",
    EVAL_secondary_structure = "Secondary structure check"
  )
  present <- intersect(names(labels), names(metrics))
  if (!length(present)) {
    stop(
      "openPrimeR metrics are missing for the selected screening pair",
      call. = FALSE
    )
  }
  percentage_metrics <- c(
    "gc_ratio_fw",
    "gc_ratio_rev",
    "Basic_Coverage_Ratio",
    "primer_specificity"
  )
  format_value <- function(value, metric) {
    value <- unlist(value, use.names = FALSE)
    if (is.logical(value)) {
      return(paste(ifelse(value, "passed", "failed"), collapse = ", "))
    }
    numeric_value <- suppressWarnings(as.numeric(value))
    if (metric %in% percentage_metrics && all(!is.na(numeric_value))) {
      numeric_value <- numeric_value * 100
    }
    if (all(!is.na(numeric_value))) {
      return(paste(
        format(round(numeric_value, 3), trim = TRUE),
        collapse = ", "
      ))
    }
    paste(gsub("[\r\n\t]+", " ", as.character(value)), collapse = ", ")
  }
  data.frame(
    metric = unname(labels[present]),
    value = vapply(
      present,
      function(metric) format_value(metrics[[metric]], metric),
      character(1)
    ),
    stringsAsFactors = FALSE
  )
}

read_primer_table <- function(path = character()) {
  columns <- c("sequence", "name", "gene", "genome", "source_gene")
  empty <- as.data.frame(setNames(
    rep(list(character()), length(columns)),
    columns
  ))
  if (!length(path)) {
    return(empty)
  }
  table <- read_tsv(
    path,
    col_types = cols(.default = col_character()),
    na = character(),
    show_col_types = FALSE
  )
  if (nrow(problems(table))) {
    stop("Primer table contains malformed TSV rows", call. = FALSE)
  }
  if (!all(columns %in% names(table))) {
    stop(
      "Primer table must contain: ",
      paste(columns, collapse = ", "),
      call. = FALSE
    )
  }
  table <- as.data.frame(table[, columns])
  table$sequence <- toupper(trimws(table$sequence))
  if (
    anyNA(table) ||
      any(!nzchar(as.matrix(table))) ||
      any(!grepl("^[ACGTRYSWKMBDHVN]+$", table$sequence))
  ) {
    stop(
      "Primer table contains empty values or invalid DNA sequences",
      call. = FALSE
    )
  }
  sources <- lapply(seq_len(nrow(table)), function(i) {
    genes <- strsplit(table$source_gene[[i]], ";", fixed = TRUE)[[1]]
    genomes <- strsplit(table$genome[[i]], ";", fixed = TRUE)[[1]]
    labels <- strsplit(table$gene[[i]], ";", fixed = TRUE)[[1]]
    if (
      length(genes) != length(genomes) ||
        length(labels) != length(genes) ||
        any(!nzchar(c(genes, genomes, labels))) ||
        any(endsWith(
          c(table$source_gene[[i]], table$genome[[i]], table$gene[[i]]),
          ";"
        )) ||
        any(labels != genes & labels != paste0(genes, "_", genomes))
    ) {
      stop(
        "Primer table has inconsistent gene/genome sources at row ",
        i,
        call. = FALSE
      )
    }
    data.frame(
      sequence = table$sequence[[i]],
      name = table$name[[i]],
      gene = labels,
      genome = genomes,
      source_gene = genes
    )
  })
  bind_rows(empty, bind_rows(sources))
}

write_unique_primers <- function(results, genome_path, previous, path) {
  successful <- results[results$status == "ok", , drop = FALSE]
  additions <- lapply(seq_len(nrow(successful)), function(i) {
    genome <- if ("genome" %in% names(successful)) {
      successful$genome[[i]]
    } else {
      tools::file_path_sans_ext(basename(genome_path))
    }
    primers <- read_tsv(
      file.path(successful$wet_lab_dir[[i]], "final_sequences.txt"),
      col_types = cols(.default = col_character()),
      show_col_types = FALSE
    )
    gene <- successful$gene[[i]]
    if (any(grepl("[;\t\r\n]", c(gene, genome)))) {
      stop(
        "Gene and genome names cannot contain semicolons, tabs or newlines",
        call. = FALSE
      )
    }
    data.frame(
      sequence = toupper(primers$sequence),
      name = primers$name,
      gene = gene,
      genome = genome,
      source_gene = gene
    )
  })
  entries <- bind_rows(previous, bind_rows(additions))
  sources <- unique(entries[, c("source_gene", "genome")])
  ambiguous <- unique(sources$source_gene[duplicated(sources$source_gene)])
  entries$gene <- ifelse(
    entries$source_gene %in% ambiguous,
    paste0(entries$source_gene, "_", entries$genome),
    entries$source_gene
  )
  rows <- lapply(unique(entries$sequence), function(sequence) {
    same <- entries[entries$sequence == sequence, , drop = FALSE]
    origins <- unique(same[, c("gene", "genome", "source_gene")])
    data.frame(
      sequence = sequence,
      name = paste(
        unique(unlist(strsplit(same$name, ";", fixed = TRUE))),
        collapse = ";"
      ),
      gene = paste(origins$gene, collapse = ";"),
      genome = paste(origins$genome, collapse = ";"),
      source_gene = paste(origins$source_gene, collapse = ";")
    )
  })
  table <- bind_rows(read_primer_table(), bind_rows(rows))
  write_tsv(table, path)
  invisible(table)
}

write_wet_lab_outputs <- function(
  wet_lab_dir,
  feature,
  design_class,
  sequences,
  sequence_purposes,
  primer_metrics,
  screening_product_sizes,
  n20_distances,
  screening_qc,
  edited_genome,
  edited_ptargets,
  ptarget_site_pair,
  pcr_products
) {
  required_metrics <- c("name", "purpose", "annealing_sequence", "tm_c")
  required_distances <- c(
    "name",
    "sequence",
    "strand",
    "genomic_coordinates",
    "left_arm_distance_bp",
    "right_arm_distance_bp"
  )
  required_screening_qc <- c(
    "pair_id",
    "filtering_level",
    "filtering_mode",
    "selection_status",
    "fallback_used",
    "warnings",
    "offtarget_products",
    "high_risk_offtarget_products",
    "perfect_3p_offtarget_sites",
    "openprimer_metrics"
  )
  required_site_pair <- c(
    "orientation",
    "site1_start",
    "site2_start"
  )
  required_pcr_products <- c(
    "name",
    "description",
    "location",
    "length_bp",
    "primers",
    "pcr_conditions",
    "sequence"
  )
  if (
    !length(sequences) ||
      length(sequence_purposes) != length(sequences) ||
      is.null(names(sequences)) ||
      anyNA(names(sequences)) ||
      any(!nzchar(names(sequences))) ||
      !all(required_metrics %in% names(primer_metrics)) ||
      !all(required_distances %in% names(n20_distances)) ||
      !all(required_screening_qc %in% names(screening_qc)) ||
      length(edited_genome) != 1L ||
      length(edited_ptargets) != nrow(n20_distances) ||
      is.null(names(edited_genome)) ||
      is.null(names(edited_ptargets)) ||
      !all(required_site_pair %in% names(ptarget_site_pair)) ||
      !nrow(pcr_products) ||
      !all(required_pcr_products %in% names(pcr_products)) ||
      !all(c("metric", "value") %in% names(screening_qc$openprimer_metrics)) ||
      !all(
        c("unsuccessful_insertion_bp", "successful_insertion_bp") %in%
          names(screening_product_sizes)
      )
  ) {
    stop("Incomplete set of WetLab results", call. = FALSE)
  }
  dir.create(wet_lab_dir, recursive = TRUE, showWarnings = FALSE)
  writeXStringSet(
    sequences,
    file.path(wet_lab_dir, "final_sequences.fasta")
  )
  sequence_table <- data.frame(
    name = names(sequences),
    sequence = as.character(sequences),
    purpose = unname(sequence_purposes),
    stringsAsFactors = FALSE
  )
  write_tsv(
    sequence_table,
    file.path(wet_lab_dir, "final_sequences.txt")
  )
  writeXStringSet(
    edited_genome,
    file.path(wet_lab_dir, "edited_genome.fasta")
  )
  writeXStringSet(
    edited_ptargets,
    file.path(wet_lab_dir, "edited_pTargets.fasta")
  )
  pcr_product_sequences <- DNAStringSet(pcr_products$sequence)
  names(pcr_product_sequences) <- pcr_products$name
  writeXStringSet(
    pcr_product_sequences,
    file.path(wet_lab_dir, "pcr_products.fasta")
  )
  write_tsv(pcr_products, file.path(wet_lab_dir, "pcr_products.tsv"))

  sequence_lines <- apply(
    sequence_table,
    1L,
    function(row) paste(row, collapse = "\t")
  )
  tm_table <- primer_metrics
  tm_table$tm_c <- format(
    round(tm_table$tm_c, 1),
    nsmall = 1,
    trim = TRUE
  )
  tm_lines <- apply(
    tm_table,
    1L,
    function(row) paste(row, collapse = "\t")
  )
  n20_table <- n20_distances[, required_distances, drop = FALSE]
  names(n20_table) <- c(
    "N20",
    "N20 sequence (5'-3')",
    "Strand",
    "Genomic coordinates",
    "Distance to left arm, bp",
    "Distance to right arm, bp"
  )
  n20_lines <- apply(
    n20_table,
    1L,
    function(row) paste(row, collapse = "\t")
  )
  openprimer_table <- screening_qc$openprimer_metrics
  names(openprimer_table) <- c("openPrimeR metric", "Value")
  openprimer_lines <- apply(
    openprimer_table,
    1L,
    function(row) paste(row, collapse = "\t")
  )
  construction_table <- data.frame(
    file = c(
      "edited_genome.fasta",
      rep("edited_pTargets.fasta", length(edited_ptargets))
    ),
    record = c(names(edited_genome), names(edited_ptargets)),
    type = c("edited_genome", rep("edited_pTarget", length(edited_ptargets))),
    length_bp = c(width(edited_genome), width(edited_ptargets)),
    stringsAsFactors = FALSE
  )
  construction_lines <- apply(
    construction_table,
    1L,
    function(row) paste(row, collapse = "\t")
  )
  pcr_table <- pcr_products[, required_pcr_products, drop = FALSE]
  names(pcr_table) <- c(
    "PCR product",
    "Description",
    "Location",
    "Length, bp",
    "Full primers",
    "PCR conditions",
    "Sequence (5'-3')"
  )
  pcr_lines <- apply(
    pcr_table,
    1L,
    function(row) paste(row, collapse = "\t")
  )
  report <- c(
    "2PAC: wet-lab report",
    paste("Target", feature$query_name, sep = "\t"),
    paste("Class", design_class, sep = "\t"),
    paste(
      "Primer filtering mode",
      sprintf(
        "%d (%s)",
        screening_qc$filtering_level,
        screening_qc$filtering_mode
      ),
      sep = "\t"
    ),
    paste("Primer QC status", screening_qc$selection_status, sep = "\t"),
    paste("QC fallback", screening_qc$fallback_used, sep = "\t"),
    paste("Primer QC warnings", screening_qc$warnings, sep = "\t"),
    "",
    "Final sequence set",
    paste(names(sequence_table), collapse = "\t"),
    sequence_lines,
    "",
    "Simulated constructs",
    paste(names(construction_table), collapse = "\t"),
    construction_lines,
    paste(
      "Restriction site pair orientation in the original pTarget",
      ptarget_site_pair$orientation,
      sep = "\t"
    ),
    "",
    "PCR products simulated by DECIPHER::AmplifyDNA and assembled full products",
    "Sequences include full primers with auxiliary 5' tails; assembly overlaps occur once.",
    paste(names(pcr_table), collapse = "\t"),
    pcr_lines,
    "",
    paste(
      "Primer annealing temperatures",
      "Tm is calculated for the annealing region without auxiliary sequences",
      sep = "\n"
    ),
    paste(names(tm_table), collapse = "\t"),
    tm_lines,
    "",
    "Screening PCR product sizes",
    paste(
      "Without successful knockout (original allele), bp",
      screening_product_sizes[["unsuccessful_insertion_bp"]],
      sep = "\t"
    ),
    paste(
      "With successful knockout (edited allele), bp",
      screening_product_sizes[["successful_insertion_bp"]],
      sep = "\t"
    ),
    "",
    "Distances from selected N20s to homology arms",
    paste(
      "Left and right arms are given in the target orientation;",
      "distance is measured between the nearest boundaries of the N20 and the arm."
    ),
    paste(names(n20_table), collapse = "\t"),
    n20_lines,
    "",
    "Screening primer QC",
    paste("Selected pair", screening_qc$pair_id, sep = "\t"),
    paste(
      "Total off-target PCR products",
      screening_qc$offtarget_products,
      sep = "\t"
    ),
    paste(
      "High-risk off-target PCR products",
      screening_qc$high_risk_offtarget_products,
      sep = "\t"
    ),
    paste(
      "Off-target sites with perfectly matching 3' ends",
      screening_qc$perfect_3p_offtarget_sites,
      sep = "\t"
    ),
    "",
    "openPrimeR quality metrics for the selected screening pair",
    paste(names(openprimer_table), collapse = "\t"),
    openprimer_lines
  )
  writeLines(
    enc2utf8(report),
    file.path(wet_lab_dir, "wet_lab_report.txt"),
    useBytes = TRUE
  )
  invisible(wet_lab_dir)
}

write_design_outputs <- function(
  input,
  feature,
  selected,
  arms,
  design_class,
  target_dir,
  log_path = NULL
) {
  trace <- arms$primer_qc_trace
  trace$output_attempts <- (trace$output_attempts %||% 0L) + 1L
  output_id <- paste0(arms$selected_pair_id, "_outputs_", trace$output_attempts)
  completed <- FALSE
  on.exit(
    {
      if (!completed) {
        for (i in seq_along(trace$ranking)) {
          trace$ranking[[i]]$selected <- FALSE
        }
      }
    },
    add = TRUE
  )
  pair <- arms$pair
  gap <- arms$ticks[[3]] - arms$ticks[[2]] - 1L
  bridge <- design_bridge(design_class, gap, input$parameters$bridge_sequence)
  bridge_trimmed_nt <- nchar(input$parameters$bridge_sequence) - nchar(bridge)
  restrict_frame_shift <- if (design_class == "cds") {
    input$parameters$cds_fs
  } else {
    input$parameters$ncrna_fs
  }
  frame_status <- if (restrict_frame_shift) {
    "divisible_by_three"
  } else {
    "not_restricted"
  }
  if (design_class == "cds") {
    if (bridge_trimmed_nt > 0L) {
      frame_status <- sprintf("bridge shortened to %d nt", nchar(bridge))
    }
  }
  check_genome_edit_restriction_sites(
    input$genome,
    arms$ticks[[2]],
    arms$ticks[[3]],
    if (feature$strand == "-") reverse_complement_string(bridge) else bridge,
    c(input$parameters$site1, input$parameters$site2)
  )
  bridge_rc <- as.character(complement(reverse(DNAString(bridge))))
  final_arms <- DNAStringSet(c(
    left_homology_arm = arms$left[
      pair$PRIMER_LEFT_pos[[1]]:pair$PRIMER_RIGHT_pos[[1]]
    ],
    right_homology_arm = arms$right[
      pair$PRIMER_LEFT_pos[[2]]:pair$PRIMER_RIGHT_pos[[2]]
    ]
  ))
  writeXStringSet(final_arms, file.path(target_dir, "homology_arms.fasta"))
  sgrnas <- DNAStringSet(paste0(
    "ACG",
    input$parameters$site1,
    substr(selected$table$target_sequence, 1, 20),
    input$parameters$sgrna_forward_annealing
  ))
  names(sgrnas) <- paste0(feature$display_name, "_sgF", seq_along(sgrnas))
  arm_primers <- DNAStringSet(c(
    homology_primer_pair(
      pair[1, , drop = FALSE],
      "left",
      bridge,
      input$parameters$site2,
      input$parameters$sgrna_product_overlap
    ),
    homology_primer_pair(
      pair[2, , drop = FALSE],
      "right",
      bridge,
      input$parameters$site2,
      input$parameters$sgrna_product_overlap
    )
  ))
  names(arm_primers) <- paste0(
    feature$display_name,
    c("_LF", "_LR", "_RF", "_RR")
  )
  sgrna_reverse <- DNAStringSet(paste0(
    input$parameters$sgrna_reverse_overhang,
    input$parameters$sgrna_reverse_annealing
  ))
  names(sgrna_reverse) <- paste0(feature$display_name, "_sgR")
  all_primers <- c(sgrnas, sgrna_reverse, arm_primers)
  writeXStringSet(all_primers, file.path(target_dir, "all_primers.fasta"))
  plain <- DNAStringSet(c(
    substr(selected$table$target_sequence, 1, 20),
    pair$PRIMER_LEFT_SEQUENCE[[1]],
    pair$PRIMER_RIGHT_SEQUENCE[[1]],
    pair$PRIMER_LEFT_SEQUENCE[[2]],
    pair$PRIMER_RIGHT_SEQUENCE[[2]]
  ))
  names(plain) <- c(names(sgrnas), names(arm_primers))
  plain_path <- file.path(target_dir, "primers_without_service_sequences.fasta")
  writeXStringSet(plain, plain_path)

  offtarget_range <- range(unlist(pair[, c("genome_start", "genome_end")]))
  config <- input$parameters$primer3_generation
  screening_range <- pmax(
    1L,
    pmin(
      as.integer(
        offtarget_range + c(-config$screening_flank, config$screening_flank)
      ),
      length(input$genome)
    )
  )
  screening_seq <- input$genome[screening_range[[1]]:screening_range[[2]]]
  screening <- callPrimer3(
    as.character(screening_seq),
    paste0(
      max(1L, length(screening_seq) - config$screening_product_slack),
      "-",
      length(screening_seq)
    ),
    c(config$min_tm, config$opt_tm, config$max_tm),
    config$max_tm_diff,
    "genome_screening",
    primer_num = config$screening_num_return,
    primer3 = input$tools$primer3,
    thermo.param = input$tools$primer3_config,
    settings = file.path(target_dir, "primer3_settings.txt"),
    report = file.path(target_dir, "genome_screening_report.txt")
  )
  if (!is.data.frame(screening) || !nrow(screening)) {
    stop("Could not design screening primers", call. = FALSE)
  }
  screening <- mutate(
    screening,
    genome_start = PRIMER_LEFT_pos + screening_range[[1]] - 1L,
    genome_end = PRIMER_RIGHT_pos + screening_range[[1]] - 1L
  )
  write_tsv(screening, file.path(target_dir, "screening_primer3_table.tsv"))
  screening_ranking <- list()
  for (screening_index in seq_len(nrow(screening))) {
    screening_row <- screening[screening_index, , drop = FALSE]
    pair_id <- sprintf("%s_screening_%02d", output_id, screening_index)
    if (!is.null(log_path)) {
      append_design_log(
        log_path,
        "primer_qc",
        "TRY",
        sprintf("pair_id=%s;reaction=scrF_scrR", pair_id)
      )
    }
    result <- evaluate_candidate_reaction(
      input,
      screening_row,
      screening_row$PRIMER_LEFT_SEQUENCE[[1]],
      screening_row$PRIMER_RIGHT_SEQUENCE[[1]],
      "scrF_scrR",
      pair_id,
      arms$primer_qc_trace
    )
    specificity <- result$specificity
    openprimer <- result$openprimer
    primer3_penalty <- if ("PRIMER_PAIR_PENALTY" %in% names(screening_row)) {
      suppressWarnings(as.numeric(screening_row$PRIMER_PAIR_PENALTY[[1]]))
    } else {
      Inf
    }
    screening_ranking[[length(screening_ranking) + 1L]] <- data.frame(
      pair_id = pair_id,
      reaction = "scrF_scrR",
      primer3_index = screening_index,
      filtering_level = input$parameters$filtering_level,
      filtering_mode = filtering_level_name(input$parameters$filtering_level),
      structure_passed = TRUE,
      specificity_passed = specificity$passed,
      openprimer_passed = !is.null(openprimer) && openprimer$passed,
      strict_qc_passed = result$policy$strict_passed,
      blocking_passed = result$policy$blocking_passed,
      n_expected_product_deviations = abs(
        specificity$n_expected_products - 1L
      ),
      n_high_risk_offtarget_products = specificity$n_high_risk_offtarget_products,
      n_all_offtarget_products = specificity$n_all_offtarget_products,
      n_perfect_3p_offtarget_sites = specificity$n_perfect_3p_offtarget_sites,
      openprimer_failed_soft_constraints = if (is.null(openprimer)) {
        0L
      } else {
        openprimer$failed_soft_constraints
      },
      openprimer_penalty = if (is.null(openprimer)) Inf else openprimer$penalty,
      low_gc_clamp_count = openprimer$low_gc_clamp_count %||% Inf,
      max_dimer_risk = if (is.null(openprimer)) {
        Inf
      } else {
        openprimer$max_dimer_risk
      },
      abs_tm_diff = if (is.null(openprimer)) Inf else openprimer$abs_tm_diff,
      primer3_pair_penalty = primer3_penalty,
      deleted_nt = gap,
      risk_warnings = if (nzchar(result$risk_warnings)) {
        paste0("scrF_scrR:", result$risk_warnings)
      } else {
        ""
      },
      rejection_reason = result$rejection_reason,
      stringsAsFactors = FALSE
    )
  }
  screening_selection <- select_best_primer_pair(bind_rows(screening_ranking))
  append_primer_qc_trace(
    arms$primer_qc_trace,
    "scrF_scrR",
    "screening_candidates",
    ranking = screening_selection$ranking
  )
  if (!is.null(log_path)) {
    for (i in seq_len(nrow(screening_selection$ranking))) {
      candidate <- screening_selection$ranking[i, , drop = FALSE]
      append_design_log(
        log_path,
        "primer_qc",
        if (candidate$selected[[1]]) "OK" else "REJECTED",
        sprintf(
          "pair_id=%s;reason=%s",
          candidate$pair_id[[1]],
          if (
            candidate$selected[[1]] &&
              isTRUE(candidate$fallback_selected[[1]])
          ) {
            candidate$risk_warnings[[1]]
          } else {
            candidate$rejection_reason[[1]]
          }
        )
      )
    }
  }
  if (is.null(screening_selection$pair)) {
    stop("All screening pairs were rejected by primer QC", call. = FALSE)
  }
  screening <- screening[
    screening_selection$pair$primer3_index[[1]],
    ,
    drop = FALSE
  ]
  selected_screening_pair_id <- screening_selection$pair$pair_id[[1]]
  screening_primers <- DNAStringSet(c(
    screening$PRIMER_LEFT_SEQUENCE[[1]],
    screening$PRIMER_RIGHT_SEQUENCE[[1]]
  ))
  names(screening_primers) <- paste0(feature$display_name, "_scr", c("F", "R"))
  screening_path <- file.path(target_dir, "screening_primers.fasta")
  writeXStringSet(screening_primers, screening_path)

  # ticks are sorted genomic coordinates of the complete selected arms.
  # Preserve both arms, including primer sites, in the original FASTA orientation.
  edited_genome <- DNAStringSet(c(
    edited_genome = c(
      input$genome[1:arms$ticks[[2]]],
      DNAString(if (feature$strand == "-") bridge_rc else bridge),
      input$genome[arms$ticks[[3]]:length(input$genome)]
    )
  ))
  writeXStringSet(edited_genome, file.path(target_dir, "edited_genome.fasta"))
  screening_product_sizes <- calculate_screening_product_sizes(
    screening,
    input$genome,
    edited_genome
  )
  pcr_products <- model_design_pcr_products(
    input,
    feature,
    pair,
    sgrnas,
    sgrna_reverse,
    arm_primers,
    screening,
    screening_primers,
    edited_genome,
    screening_product_sizes
  )
  edited_ptargets <- model_edited_ptargets(
    input$target_plasmid_sequence,
    pcr_products$sequence[startsWith(pcr_products$name, "sgRNA_N20_")],
    pcr_products$sequence[pcr_products$name == "left_homology_arm"],
    bridge,
    pcr_products$sequence[pcr_products$name == "right_homology_arm"],
    input$parameters$site1,
    input$parameters$site2,
    feature$display_name,
    input$parameters$ptarget_cassette_arc,
    input$parameters$sgrna_product_overlap
  )
  pcr_products <- bind_rows(
    pcr_products,
    data.frame(
      name = paste0("concatinate_pcr_product_", seq_along(sgrnas)),
      description = paste0(
        "Assembled sgRNA cassette and both homology arms for N20_",
        seq_along(sgrnas)
      ),
      location = "sgRNA cassette + left homology arm + right homology arm (target orientation)",
      length_bp = nchar(edited_ptargets$assembled),
      primers = paste(names(sgrnas), names(arm_primers)[[4L]], sep = ";"),
      pcr_conditions = "Overlap assembly of simulated PCR products; overlaps included once",
      sequence = edited_ptargets$assembled
    )
  )
  pcr_product_sequences <- DNAStringSet(pcr_products$sequence)
  names(pcr_product_sequences) <- pcr_products$name
  writeXStringSet(
    pcr_product_sequences,
    file.path(target_dir, "pcr_products.fasta")
  )
  write_tsv(pcr_products, file.path(target_dir, "pcr_products.tsv"))
  writeXStringSet(
    edited_ptargets$sequences,
    file.path(target_dir, "edited_pTargets.fasta")
  )
  final_sequences <- c(all_primers, screening_primers)
  primer_purposes <- c(
    "left_arm_forward_primer",
    "left_arm_reverse_primer",
    "right_arm_forward_primer",
    "right_arm_reverse_primer",
    "screening_forward_primer",
    "screening_reverse_primer"
  )
  sequence_purposes <- c(
    rep("sgRNA_forward_oligo", length(sgrnas)),
    "sgRNA_reverse_oligo",
    primer_purposes
  )
  primer_metrics <- data.frame(
    name = c(names(arm_primers), names(screening_primers)),
    purpose = primer_purposes,
    annealing_sequence = c(
      pair$PRIMER_LEFT_SEQUENCE[[1]],
      pair$PRIMER_RIGHT_SEQUENCE[[1]],
      pair$PRIMER_LEFT_SEQUENCE[[2]],
      pair$PRIMER_RIGHT_SEQUENCE[[2]],
      screening$PRIMER_LEFT_SEQUENCE[[1]],
      screening$PRIMER_RIGHT_SEQUENCE[[1]]
    ),
    tm_c = c(
      pair$PRIMER_LEFT_TM[[1]],
      pair$PRIMER_RIGHT_TM[[1]],
      pair$PRIMER_LEFT_TM[[2]],
      pair$PRIMER_RIGHT_TM[[2]],
      screening$PRIMER_LEFT_TM[[1]],
      screening$PRIMER_RIGHT_TM[[1]]
    ),
    stringsAsFactors = FALSE
  )
  selected_ranking <- bind_rows(arms$primer_qc_trace$ranking)
  selected_ranking <- selected_ranking[
    selected_ranking$selected,
    ,
    drop = FALSE
  ]
  homology_rank <- selected_ranking[
    selected_ranking$pair_id == arms$selected_pair_id,
    ,
    drop = FALSE
  ]
  screening_rank <- selected_ranking[
    selected_ranking$pair_id == selected_screening_pair_id,
    ,
    drop = FALSE
  ]
  selected_openprimer <- bind_rows(Filter(
    function(metrics) {
      "pair_id" %in%
        names(metrics) &&
        any(metrics$pair_id == selected_screening_pair_id)
    },
    arms$primer_qc_trace$openprimer
  ))
  selected_openprimer <- selected_openprimer[
    selected_openprimer$pair_id == selected_screening_pair_id,
    ,
    drop = FALSE
  ]
  if (
    nrow(homology_rank) != 1L ||
      nrow(screening_rank) != 1L ||
      nrow(selected_openprimer) != 1L
  ) {
    stop("Could not collect QC for the selected screening pair", call. = FALSE)
  }
  qc_warnings <- unique(trimws(c(
    homology_rank$risk_warnings[[1]],
    screening_rank$risk_warnings[[1]]
  )))
  qc_warnings <- qc_warnings[nzchar(qc_warnings)]
  fallback_used <- any(c(
    homology_rank$fallback_selected[[1]],
    screening_rank$fallback_selected[[1]]
  ))
  warning_text <- if (length(qc_warnings)) {
    paste(qc_warnings, collapse = "; ")
  } else {
    "none"
  }
  has_qc_warnings <- length(qc_warnings) > 0L
  qc_status <- if (has_qc_warnings) "selected_with_warnings" else "strict_pass"
  if (has_qc_warnings) {
    detail <- sprintf(
      "filtering_level=%d;target=%s;warnings=%s",
      input$parameters$filtering_level,
      feature$query_name,
      warning_text
    )
    if (!is.null(log_path)) {
      append_design_log(log_path, "primer_qc", "WARNING", detail)
    }
    warning(
      sprintf(
        "[%s] Selected primers have QC risks (%s): %s",
        feature$query_name,
        filtering_level_name(input$parameters$filtering_level),
        warning_text
      ),
      call. = FALSE,
      immediate. = TRUE
    )
  }
  n20_distances <- calculate_n20_arm_distances(
    selected$table,
    arms$ticks,
    feature$strand
  )
  screening_qc <- list(
    pair_id = selected_screening_pair_id,
    filtering_level = input$parameters$filtering_level,
    filtering_mode = filtering_level_name(input$parameters$filtering_level),
    selection_status = qc_status,
    fallback_used = fallback_used,
    warnings = warning_text,
    offtarget_products = screening_rank$n_all_offtarget_products[[1]],
    high_risk_offtarget_products = screening_rank$n_high_risk_offtarget_products[[
      1
    ]],
    perfect_3p_offtarget_sites = screening_rank$n_perfect_3p_offtarget_sites[[
      1
    ]],
    openprimer_metrics = format_openprimer_report_metrics(selected_openprimer)
  )

  writeLines(
    c(
      paste("target", feature$query_name, sep = "\t"),
      paste("class", design_class, sep = "\t"),
      paste("filtering_level", input$parameters$filtering_level, sep = "\t"),
      paste(
        "filtering_mode",
        filtering_level_name(input$parameters$filtering_level),
        sep = "\t"
      ),
      paste("primer_qc_selection_status", qc_status, sep = "\t"),
      paste("primer_qc_fallback_used", fallback_used, sep = "\t"),
      paste("primer_qc_warnings", warning_text, sep = "\t"),
      paste("n20_count", nrow(selected$table), sep = "\t"),
      paste("ptarget_site1", input$parameters$site1, sep = "\t"),
      paste("ptarget_site2", input$parameters$site2, sep = "\t"),
      paste(
        "ptarget_cassette_arc",
        input$parameters$ptarget_cassette_arc,
        sep = "\t"
      ),
      paste(
        "ptarget_cassette_length_bp",
        input$parameters$ptarget_cassette_length,
        sep = "\t"
      ),
      paste(
        "ptarget_original_n20",
        input$parameters$ptarget_original_n20,
        sep = "\t"
      ),
      paste(
        "ptarget_sgrna_scaffold",
        input$parameters$sgrna_scaffold,
        sep = "\t"
      ),
      paste(
        "ptarget_sgrna_forward_annealing",
        input$parameters$sgrna_forward_annealing,
        sep = "\t"
      ),
      paste(
        "ptarget_sgrna_reverse_annealing",
        input$parameters$sgrna_reverse_annealing,
        sep = "\t"
      ),
      paste(
        "ptarget_sgrna_annealing_temp_c",
        input$parameters$sgrna_annealing_temp_c,
        sep = "\t"
      ),
      paste(
        "ptarget_site_pair_orientation",
        edited_ptargets$restriction_pair$orientation,
        sep = "\t"
      ),
      paste(
        "edited_ptarget_count",
        length(edited_ptargets$sequences),
        sep = "\t"
      ),
      paste(
        "n20_strands",
        paste(sort(unique(selected$table$strand)), collapse = ","),
        sep = "\t"
      ),
      paste(
        "n20_offtarget_thresholds",
        paste(input$parameters$n20_offtarget, collapse = ","),
        sep = "\t"
      ),
      paste(
        "n20_arm_min_distance",
        input$parameters$n20_arm_min_distance,
        sep = "\t"
      ),
      paste("deleted_nt", gap, sep = "\t"),
      paste("bridge_sequence", input$parameters$bridge_sequence, sep = "\t"),
      paste("effective_bridge", bridge, sep = "\t"),
      paste("effective_bridge_length", nchar(bridge), sep = "\t"),
      paste("bridge_trimmed_nt", bridge_trimmed_nt, sep = "\t"),
      paste(
        "genomic_bridge",
        if (feature$strand == "-") bridge_rc else bridge,
        sep = "\t"
      ),
      paste(
        "n20_mid_closeness_max",
        input$parameters$n20_mid_closeness_max,
        sep = "\t"
      ),
      paste("frame_status", frame_status, sep = "\t"),
      paste("left_arm_nt", length(final_arms[[1]]), sep = "\t"),
      paste("right_arm_nt", length(final_arms[[2]]), sep = "\t"),
      paste(
        "left_forward_primer_tm",
        round(pair$PRIMER_LEFT_TM[[1]], 1),
        sep = "\t"
      ),
      paste(
        "left_reverse_primer_tm",
        round(pair$PRIMER_RIGHT_TM[[1]], 1),
        sep = "\t"
      ),
      paste(
        "right_forward_primer_tm",
        round(pair$PRIMER_LEFT_TM[[2]], 1),
        sep = "\t"
      ),
      paste(
        "right_reverse_primer_tm",
        round(pair$PRIMER_RIGHT_TM[[2]], 1),
        sep = "\t"
      ),
      paste(
        "screening_forward_tm",
        round(screening$PRIMER_LEFT_TM[[1]], 1),
        sep = "\t"
      ),
      paste(
        "screening_reverse_tm",
        round(screening$PRIMER_RIGHT_TM[[1]], 1),
        sep = "\t"
      ),
      paste(
        "screening_unsuccessful_insertion_bp",
        screening_product_sizes[["unsuccessful_insertion_bp"]],
        sep = "\t"
      ),
      paste(
        "screening_successful_insertion_bp",
        screening_product_sizes[["successful_insertion_bp"]],
        sep = "\t"
      ),
      paste("homology_pair_id", arms$selected_pair_id, sep = "\t"),
      paste("screening_pair_id", selected_screening_pair_id, sep = "\t"),
      paste(
        "primer_qc_homology_offtarget_products",
        homology_rank$n_all_offtarget_products[[1]],
        sep = "\t"
      ),
      paste(
        "primer_qc_screening_offtarget_products",
        screening_rank$n_all_offtarget_products[[1]],
        sep = "\t"
      ),
      paste(
        "primer_qc_homology_openprimer_penalty",
        homology_rank$openprimer_penalty[[1]],
        sep = "\t"
      ),
      paste(
        "primer_qc_screening_openprimer_penalty",
        screening_rank$openprimer_penalty[[1]],
        sep = "\t"
      )
    ),
    file.path(target_dir, "report.tsv")
  )
  completed <- TRUE
  list(
    all_primers_path = file.path(target_dir, "all_primers.fasta"),
    plain_path = plain_path,
    screening_path = screening_path,
    wet_lab = list(
      sequences = final_sequences,
      sequence_purposes = sequence_purposes,
      primer_metrics = primer_metrics,
      screening_product_sizes = screening_product_sizes,
      n20_distances = n20_distances,
      screening_qc = screening_qc,
      edited_genome = edited_genome,
      edited_ptargets = edited_ptargets$sequences,
      ptarget_site_pair = edited_ptargets$restriction_pair,
      pcr_products = pcr_products
    ),
    primer_qc_trace = arms$primer_qc_trace,
    homology_pair_id = arms$selected_pair_id,
    screening_pair_id = selected_screening_pair_id
  )
}

append_design_log <- function(log_path, stage, status, detail = "") {
  line <- paste(
    format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
    stage,
    status,
    detail,
    sep = "\t"
  )
  cat(line, "\n", file = log_path, append = TRUE, sep = "")
}

run_design_stage <- function(stage, log_path, expression) {
  append_design_log(log_path, stage, "START")
  tryCatch(
    {
      value <- force(expression)
      append_design_log(log_path, stage, "OK")
      value
    },
    error = function(e) {
      reason <- conditionMessage(e)
      error_stage <- if (!is.null(e$stage)) e$stage else stage
      append_design_log(log_path, error_stage, "ERROR", reason)
      stop(structure(
        list(
          message = reason,
          call = NULL,
          stage = error_stage,
          parent = e
        ),
        class = c("design_stage_error", "error", "condition")
      ))
    }
  )
}

design_from_grna_pool <- function(
  input,
  feature,
  grnas,
  design_class,
  target_dir,
  log_path
) {
  attempted_sets <- new.env(parent = emptyenv())
  primer_qc_trace <- new_primer_qc_trace()
  attempts <- 0L
  max_attempts <- if (design_class == "ncrna") input$parameters$ncrna_max_n20_attempts %||% 3L else Inf
  termination <- "aborted"
  on.exit(update_target_report(target_dir, list(n20_sets_checked = attempts,
    n20_attempt_limit = max_attempts, n20_search_termination = termination)), add = TRUE)
  last_failure_stage <- "homology_arms"
  result <- visit_grna_sets(
    grnas,
    input$parameters$n20_mn,
    input$parameters$n20_strands,
    function(candidates) {
      selected <- list(
        table = candidates,
        n20_range = range(c(candidates$n20_start, candidates$n20_end))
      )
      range_key <- paste(selected$n20_range, collapse = ":")
      set_key <- paste(c(range_key, candidates$target_sequence), collapse = ":")
      if (design_class == "ncrna") set_key <- paste(sort(paste(candidates$genomic_location,
        candidates$strand, candidates$target_sequence, sep = ":")), collapse = ";")
      if (exists(set_key, envir = attempted_sets, inherits = FALSE)) {
        return(NULL)
      }
      if (attempts >= max_attempts) {
        termination <<- "attempt_limit_reached"
        return(list(limit_reached = TRUE))
      }
      assign(set_key, TRUE, envir = attempted_sets)
      attempts <<- attempts + 1L
      detail <- sprintf(
        "set=%d;n20=%s;range=%s",
        attempts,
        paste(candidates$genomic_location, collapse = ","),
        range_key
      )
      append_design_log(log_path, "homology_arms", "TRY", detail)
      # TODO: Match ncRNA screening/output retries to the CDS path: validate
      # outputs after selecting homology arms, then advance to the next N20 set
      # on rejection instead of trying more arm pairs for the same set.
      validate_outputs <- function(arms) {
        output <- tryCatch(write_design_outputs(input, feature, selected, arms,
          design_class, target_dir, log_path), error = identity)
        if (inherits(output, "error")) {
          if (inherits(output, "primer3_error")) stop(output)
          last_failure_stage <<- "design_outputs"
          append_design_log(log_path, "design_outputs", "REJECTED",
            sprintf("set=%d;pair=%s;reason=%s", attempts, arms$selected_pair_id, conditionMessage(output)))
          return(NULL)
        }
        output
      }
      arms <- design_homology_arms(
        input,
        feature,
        selected,
        design_class,
        target_dir,
        primer_qc_trace,
        log_path,
        attempts,
        validate_design = if (design_class == "ncrna") validate_outputs else NULL
      )
      if (is.null(arms)) {
        last_failure_stage <<- if (length(primer_qc_trace$ranking)) {
          "primer_qc"
        } else {
          "homology_arms"
        }
        append_design_log(
          log_path,
          "homology_arms",
          "REJECTED",
          sprintf("set=%d", attempts)
        )
        return(NULL)
      }
      append_design_log(
        log_path,
        "design_outputs",
        "TRY",
        sprintf("set=%d", attempts)
      )
      output_attempt <- tryCatch(
        list(
          ok = TRUE,
          value = if (design_class == "ncrna") arms$validated_outputs else write_design_outputs(
            input,
            feature,
            selected,
            arms,
            design_class,
            target_dir,
            log_path
          )
        ),
        error = function(e) list(ok = FALSE, error = e)
      )
      if (!output_attempt$ok) {
        if (inherits(output_attempt$error, "primer3_error")) {
          stop(output_attempt$error)
        }
        last_failure_stage <<- if (
          grepl(
            "primer QC|openPrimeR|constraint|specificity",
            conditionMessage(output_attempt$error),
            ignore.case = TRUE
          )
        ) {
          "primer_qc"
        } else {
          "design_outputs"
        }
        append_design_log(
          log_path,
          "design_outputs",
          "REJECTED",
          sprintf(
            "set=%d;reason=%s",
            attempts,
            conditionMessage(output_attempt$error)
          )
        )
        return(NULL)
      }
      append_design_log(
        log_path,
        "design_outputs",
        "OK",
        sprintf("set=%d", attempts)
      )
      write_primer_qc_trace(primer_qc_trace, target_dir)
      termination <<- "success"
      list(
        selected = selected,
        arms = arms,
        primer_paths = output_attempt$value,
        attempts = attempts
      )
    }
  )
  if (is.null(result) || isTRUE(result$limit_reached)) {
    termination <- if (attempts >= max_attempts) "attempt_limit_reached" else "candidates_exhausted"
    write_primer_qc_trace(primer_qc_trace, target_dir)
    reason <- sprintf(
      paste(
        "Could not complete the design for any valid N20 set",
        "(unique N20 sets checked: %d; %s)"
      ),
      attempts, termination
    )
    append_design_log(log_path, "n20_search", "STOP", reason)
    stop(structure(
      list(
        message = reason,
        call = NULL,
        stage = last_failure_stage
      ),
      class = c("grna_sets_exhausted", "error", "condition")
    ))
  }
  result
}

write_target_error <- function(
  path,
  gene_name,
  design_class,
  stage,
  reason
) {
  writeLines(
    c(
      paste("timestamp", format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"), sep = "\t"),
      paste("gene", gene_name, sep = "\t"),
      paste("class", design_class, sep = "\t"),
      paste("stage", stage, sep = "\t"),
      paste("reason", reason, sep = "\t")
    ),
    path
  )
}

# Summary consumers split unquoted records on tabs and physical line endings.
tsv_text <- function(value) gsub("[\r\n\t]+", " ", value)

write_design_summary <- function(results, path) {
  if ("reason" %in% names(results)) results$reason <- tsv_text(results$reason)
  write_tsv(results, path, escape = "none")
}

update_target_report <- function(target_dir, values) {
  path <- file.path(target_dir, "report.tsv")
  previous <- if (file.exists(path)) readLines(path, warn = FALSE) else character()
  previous <- previous[!sub("\t.*$", "", previous) %in% names(values)]
  added <- vapply(names(values), function(name) {
    paste(name, tsv_text(paste(values[[name]], collapse = ";")), sep = "\t")
  }, character(1))
  writeLines(c(previous, added), path)
}

strategy_report <- function(feature, design_class, strategy_reason, arms = NULL) {
  values <- list(annotation_type = feature$annotation_type, strategy = design_class,
    strategy_reason = strategy_reason, target_start = feature$start, target_end = feature$end)
  if (design_class == "ncrna") {
    bounds <- feature$deletion_bounds
    values <- c(values, list(allowed_deletion_start = bounds$start,
      allowed_deletion_end = bounds$end, left_neighbor = bounds$left_neighbor,
      right_neighbor = bounds$right_neighbor, overlapping_neighbors = bounds$overlapping_neighbors,
      ncrna_neighbor_buffer = bounds$buffer))
  }
  if (!is.null(arms)) {
    values <- c(values, list(deletion_start = arms$ticks[[2]] + 1L,
      deletion_end = arms$ticks[[3]] - 1L))
    if (design_class == "ncrna") values <- c(values, list(
      left_expansion_nt = feature$start - values$deletion_start,
      right_expansion_nt = values$deletion_end - feature$end))
  }
  values
}

design_target <- function(input, genome_name, gene_name, design_class,
                          strategy_reason = paste0("explicit --", design_class)) {
  layout <- output_layout(input$output_dir)
  folder <- check_target_directories(layout, gene_name)
  target_dir <- file.path(layout$tech_report, folder)
  wet_lab_dir <- file.path(layout$wet_lab, folder)
  feature_index <- tryCatch(
    find_target_feature(input$annotation, gene_name),
    error = function(e) NA_integer_
  )
  if (is.na(feature_index)) {
    # A missing target must not retain artifacts from an earlier successful run.
    remove_output_paths(c(target_dir, wet_lab_dir), recursive = TRUE)
  }
  dir.create(target_dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(gene_name, file.path(target_dir, ".target-name"))
  if (is.na(feature_index)) {
    reason <- sprintf("Gene '%s' is absent from annotation '%s' for genome '%s'.",
                      gene_name, input$annotation_path, genome_name)
    message("[MISSING] ", reason)
    writeLines(reason, file.path(target_dir, "missing_gene.txt"))
    return(data.frame(
      gene = gene_name,
      class = design_class,
      output_dir = target_dir,
      status = "missing",
      stage = "feature_lookup",
      reason = reason,
      wet_lab_dir = NA_character_
    ))
  }
  remove_output_paths(file.path(target_dir, "missing_gene.txt"))
  remove_output_paths(file.path(
    wet_lab_dir,
    c(
      "final_sequences.fasta",
      "final_sequences.txt",
      "wet_lab_report.txt",
      "edited_genome.fasta",
      "edited_pTargets.fasta",
      "pcr_products.fasta",
      "pcr_products.tsv"
    )
  ))
  log_path <- file.path(target_dir, "design.log")
  error_path <- file.path(target_dir, "error.txt")
  writeLines(
    paste(
      format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
      "target",
      "START",
      sprintf("gene=%s;class=%s", gene_name, design_class),
      sep = "\t"
    ),
    log_path
  )
  if (file.exists(error_path)) {
    remove_output_paths(error_path)
  }
  writeLines(character(), file.path(target_dir, "report.tsv"))
  message(sprintf("[%s] %s", design_class, gene_name))
  tryCatch(
    {
      feature <- run_design_stage(
        "feature_lookup",
        log_path,
        feature_record(input, gene_name)
      )
      if (design_class == "ncrna") feature$deletion_bounds <- ncrna_deletion_bounds(input, feature)
      update_target_report(target_dir, c(strategy_report(feature, design_class, strategy_reason),
        list(n20_sets_checked = 0L, n20_search_termination = "not_started")))
      if (design_class == "ncrna" && nzchar(feature$deletion_bounds$reason)) {
        run_design_stage("deletion_bounds", log_path, stop(feature$deletion_bounds$reason, call. = FALSE))
      }
      run_design_stage(
        "chopchop",
        log_path,
        run_chopchop(
          input,
          genome_name,
          feature,
          design_class,
          target_dir
        )
      )
      grnas <- run_design_stage(
        "n20_filter",
        log_path,
        filter_grnas(
          file.path(target_dir, "n20_table.tsv"),
          feature,
          design_class,
          input$parameters$n20_offtarget,
          input$genome,
          input$parameters$n20_mid_closeness_max
        )
      )
      grnas <- run_design_stage(
        "n20_pool",
        log_path,
        prepare_grna_pool(
          grnas,
          input$parameters$n20_mn,
          input$parameters$n20_strands
        )
      )
      design <- run_design_stage(
        "homology_arms",
        log_path,
        design_from_grna_pool(
          input,
          feature,
          grnas,
          design_class,
          target_dir,
          log_path
        )
      )
      run_design_stage(
        "n20_output",
        log_path,
        write_selected_grnas(design$selected, feature, target_dir)
      )
      update_target_report(target_dir, strategy_report(feature, design_class, strategy_reason, design$arms))
      run_design_stage(
        "wet_lab_output",
        log_path,
        write_wet_lab_outputs(
          wet_lab_dir,
          feature,
          design_class,
          design$primer_paths$wet_lab$sequences,
          design$primer_paths$wet_lab$sequence_purposes,
          design$primer_paths$wet_lab$primer_metrics,
          design$primer_paths$wet_lab$screening_product_sizes,
          design$primer_paths$wet_lab$n20_distances,
          design$primer_paths$wet_lab$screening_qc,
          design$primer_paths$wet_lab$edited_genome,
          design$primer_paths$wet_lab$edited_ptargets,
          design$primer_paths$wet_lab$ptarget_site_pair,
          design$primer_paths$wet_lab$pcr_products
        )
      )
      append_design_log(log_path, "target", "OK")
      data.frame(
        gene = gene_name,
        class = design_class,
        output_dir = target_dir,
        status = "ok",
        stage = NA_character_,
        reason = NA_character_,
        wet_lab_dir = wet_lab_dir
      )
    },
    error = function(e) {
      stage <- if (inherits(e, "design_stage_error")) {
        e$stage
      } else {
        "unknown"
      }
      reason <- conditionMessage(e)
      update_target_report(target_dir, list(failure_stage = stage, failure_reason = reason))
      write_target_error(
        error_path,
        gene_name,
        design_class,
        stage,
        reason
      )
      append_design_log(log_path, "target", "ERROR", paste(stage, reason))
      stop(structure(
        list(
          message = reason,
          call = NULL,
          gene = gene_name,
          design_class = design_class,
          stage = stage,
          target_dir = target_dir
        ),
        class = c("target_design_error", "error", "condition")
      ))
    }
  )
}

register_parallel_backend <- function(threads) {
  foreach::registerDoSEQ()
  if (threads == 1L) {
    return(NULL)
  }
  cluster <- parallel::makePSOCKcluster(threads)
  tryCatch(doParallel::registerDoParallel(cluster), error = function(e) {
    parallel::stopCluster(cluster)
    stop(e)
  })
  cluster
}

main <- function(args = commandArgs(trailingOnly = TRUE)) {
  cli <- parse_designer_args(args)
  previous_primers <- read_primer_table(cli$primer_table)
  configure_openprimer_environment()
  cluster <- register_parallel_backend(cli$threads)
  if (!is.null(cluster)) {
    on.exit(
      {
        parallel::stopCluster(cluster)
        foreach::registerDoSEQ()
      },
      add = TRUE
    )
  }
  message(sprintf(
    "[parallel] backend=%s workers=%d",
    foreach::getDoParName(),
    foreach::getDoParWorkers()
  ))
  multiple <- length(cli$genome) > 1L
  genome_names <- tools::file_path_sans_ext(basename(cli$genome))
  results <- lapply(seq_along(cli$genome), function(i) {
    current <- cli
    current$genome <- cli$genome[[i]]
    current$genome_annotation <- cli$genome_annotation[[i]]
    current$annotation_format <- if (length(cli$annotation_format) == 1L) {
      cli$annotation_format
    } else {
      cli$annotation_format[[i]]
    }
    if (multiple) {
      current$output_dir <- file.path(cli$output_dir, genome_names[[i]])
      message(sprintf("[genome %d/%d] %s", i, length(cli$genome), genome_names[[i]]))
    }
    result <- run_genome(current, if (multiple) read_primer_table() else previous_primers)
    if (multiple) result$genome <- genome_names[[i]]
    result
  })
  results <- bind_rows(results)
  if (multiple) {
    write_design_summary(results, file.path(cli$output_dir, "design_summary.tsv"))
    write_unique_primers(
      results, cli$genome, previous_primers,
      file.path(cli$output_dir, "unique_primers.tsv")
    )
  }
  invisible(results)
}

run_genome <- function(cli, previous_primers = read_primer_table()) {
  input <- make_design_input(cli)
  targets <- resolve_targets(cli, input$annotation)
  # Check the whole batch before replacing any previous reports.
  check_target_directories(output_layout(input$output_dir), targets$gene)
  has_targets <- any(!is.na(targets$feature_index))
  message(sprintf(
    "[QC] filtering_level=%d (%s)",
    input$parameters$filtering_level,
    filtering_level_name(input$parameters$filtering_level)
  ))
  loaded_openprimer <- if (has_targets) tryCatch(
    load_openprimer_settings(
      input$parameters$primer_qc,
      input$parameters$primer3_buffer
    ),
    error = identity
  ) else NULL
  if (inherits(loaded_openprimer, "error")) {
    assign(
      ".openprimer_load_error",
      conditionMessage(loaded_openprimer),
      input$primer_qc_cache
    )
    warning(
      sprintf(
        "openPrimeR QC unavailable: %s",
        conditionMessage(loaded_openprimer)
      ),
      call. = FALSE,
      immediate. = TRUE
    )
  } else {
    assign(".openprimer_settings", loaded_openprimer, input$primer_qc_cache)
  }
  dir.create(input$output_dir, recursive = TRUE, showWarnings = FALSE)
  layout <- output_layout(input$output_dir)
  dir.create(layout$wet_lab, recursive = TRUE, showWarnings = FALSE)
  dir.create(layout$tech_report, recursive = TRUE, showWarnings = FALSE)
  write_tsv(targets, file.path(layout$tech_report, "target_strategies.tsv"))
  write_run_parameters(
    input,
    targets,
    file.path(layout$tech_report, "run_parameters.tsv")
  )
  genome_name <- tools::file_path_sans_ext(basename(input$genome_path))
  if (has_targets) {
    genome_assets <- prepare_chopchop_assets(input)
    chopchop_config <- configure_chopchop(input, genome_assets)
    if (
      !file.copy(
        chopchop_config,
        file.path(layout$tech_report, "chopchop_config.json"),
        overwrite = TRUE
      )
    ) {
      stop(
        "Could not save the CHOPCHOP configuration to TechReport",
        call. = FALSE
      )
    }
  }
  results <- lapply(seq_len(nrow(targets)), function(i) {
    tryCatch(
      design_target(
        input,
        genome_name,
        targets$gene[[i]],
        targets$class[[i]],
        targets$strategy_reason[[i]]
      ),
      error = function(e) {
        stage <- if (inherits(e, "target_design_error")) {
          e$stage
        } else {
          "unknown"
        }
        output_dir <- if (inherits(e, "target_design_error")) {
          e$target_dir
        } else {
          NA_character_
        }
        message(sprintf(
          "[ERROR] gene=%s class=%s stage=%s: %s",
          targets$gene[[i]],
          targets$class[[i]],
          stage,
          conditionMessage(e)
        ))
        data.frame(
          gene = targets$gene[[i]],
          class = targets$class[[i]],
          output_dir = output_dir,
          status = "error",
          stage = stage,
          reason = conditionMessage(e),
          wet_lab_dir = NA_character_
        )
      }
    )
  })
  results <- bind_rows(results)
  write_design_summary(results, file.path(layout$tech_report, "design_summary.tsv"))
  write_unique_primers(
    results,
    input$genome_path,
    previous_primers,
    file.path(layout$wet_lab, "unique_primers.tsv")
  )
  invisible(results)
}

if (sys.nframe() == 0) {
  main()
}
