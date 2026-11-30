# make_dada2_fasta_from_xlsx_db.R
#
# Build DADA2-compatible reference FASTA files for the rbcL 263 bp
# metabarcoding fragment from the Diat.barcode Excel release.
#
# This script is meant to be run manually. It is NOT executed when the
# diatbarcode package is loaded.
#
# Tested on Diat.barcode releases 15.2, 15.3 (2025-09-04) and 16.3
# (2026-06-02), with R 4.x and DADA2 1.30. Releases older than v15 used a
# different xlsx layout and are not supported.
#
# Validation: on v15.2, with BACKBONE = "RCM" and DROP_IUPAC = FALSE, the
# script yields exactly the same set of unique 263 bp sequences as the
# official "diat_barcode_v15_2_tax_assign_dada2.fa" (2,426).
#
# ---------------------------------------------------------------------------
# WHAT IT DOES
#   1. Reads sequences_info and the taxonomy sheets (taxo_RCM, and
#      taxo_Kociolek from v16.3 or taxo_Adl up to v16.2).
#   2. Applies version-specific fixes to the taxonomy sheets. Each fix runs
#      only if the problem is still present, and each one is logged.
#   3. Locates the 263 bp fragment (Diat_rbcL_708F / R3 primers removed) in
#      the alignment column. It masks the primers in the "Rbcl-263bp"
#      sequences and takes the most common start/end column pair.
#   4. Cuts that window from every aligned rbcL sequence and filters:
#      mandatory no terminal gaps (fragment fully covered) and default but optional: no internal
#      gaps, no IUPAC ambiguity codes, no homopolymer > 8 nt (as in the
#      original Rsyst/Diat.barcode procedure, doi:10.15454/HYRVUH).
#   5. Rebuilds the lineage of each species by walking up the parent chain
#      of the chosen taxonomic backbone (falling back to taxo_RCM above the
#      backbone's top rank, e.g. above phylum for taxo_Kociolek).
#   6. Dereplicates the sequences. A sequence shared by several species is
#      resolved by the first rule that applies:
#        a. your input in the curation sheet (CURATION_FILE): keep / drop
#        b. the expert choice of an earlier release (EXPERT_FILE, e.g. v9),
#           if that release had the same conflict
#        c. automatic: "sp.", "cf.", "aff." records yield to a named species
#           of the same genus (UNNAMED_YIELD), then CONFLICT_MODE ("top" or
#           "lca") decides among the rest.
#   7. Writes:
#        <db>_tax_assign_dada2.fa                  -> dada2::assignTaxonomy()
#        report_sequence_species_conflicts.xlsx    -> curation sheet
#        correspondence_<db>.csv                   -> every record: original
#                                                     name, assigned name
#      plus CSV reports (write.csv2, ";" separator) and a run summary that
#      lists the taxLevels to give to assignTaxonomy().
#
# CURATION WORKFLOW
#   1. Run the script. If CURATION_FILE does not exist, it is created from
#      the conflict report.
#   2. Open CURATION_FILE. Each group is one shared sequence; the column
#      "why" says in one sentence how it was resolved. Where you disagree,
#      write keep or drop in the yellow "decision" column. The "how_to"
#      sheet explains the values.
#   3. Run the script again. Your input is matched by sequence + species
#      name, so it carries over to new releases. The new report in `outdir`
#      shows your input and its result; you can use it as your next
#      CURATION_FILE. The original xlsx is never modified.
# ---------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(readxl)
  library(dplyr)
  library(stringr)
  library(Biostrings)
  library(purrr)
  library(tibble)
  library(tidyr)
  library(openxlsx)
})


# SETTINGS ####################################################################

## Path to the downloaded Diat.barcode xlsx: ####
dbfile <- "2026-06-02-Diat.barcode_release-version 16.3.xlsx"

## Output folder (created if missing). Reports and FASTA files go here. ####
outdir <- "diatbarcode_dada2_out"

## Taxonomic backbone ####
##  "auto"     : taxo_Kociolek if the sheet exists (v16.3+), otherwise taxo_RCM
##  "Kociolek" : taxo_Kociolek up to phylum, taxo_RCM above
##               -> Kingdom;Subkingdom;Phylum;Class;Order;Family;Genus;Species
##  "RCM"      : taxo_RCM only; same 8 ranks; reproduces the official
##               v15.2 DADA2 FASTA layout
##  "Adl"      : taxo_Adl (v15.x - v16.2) above family, 10 ranks
##               Empire;Kingdom;Subkingdom;Subphylum;Class;Subclass;Order;...
BACKBONE <- "auto"

## Primers  #### 
## (NOT ORIGINAL, BUT DEGENERATE SEQUENCE for simplicity in this script. IN LAB USE THE ORIGINAL versions 3 fwd / 2 rev from Vasselon et al. 2017). Length 263 bp is without primers (312 bp including primers) ####
F_PRIMER <- "AGGTGAARYWAAAGGTTCWTAYTTAAA"  # Diat_rbcL_708F (degenerate sequence, NOT intended for lab use)
R_PRIMER <- "CCTTCTAATTTACCWACWACTG"       # R3 (degenerate sequence, NOT intended for lab use)
EXPECTED_LENGTH <- 263

## Values of "Amplified region" treated as rbcL (case-insensitive).
## NB: v16.1+ added ~1,200 sequences labelled "rbcL" (capital L).
RBCL_REGIONS <- c("rbcl", "rbcl-263bp")
REGION_263   <- "rbcl-263bp"   # used to locate the fragment

## Manual override of the fragment boundaries in alignment columns, for
## example c(start = 871, end = 1133) for v15.x. Leave NULL to detect them.
## The columns change whenever the alignment is redone.
BOUNDS_OVERRIDE <- NULL

## Quality filters ####
KEEP_INFRAME_DELETIONS <- FALSE # TRUE keeps sequences whose internal gaps
                                # total a multiple of 3 nt (exported ungapped)
DROP_IUPAC        <- TRUE       # drop sequences with N, R, Y, ... in window.
                                # The official v15.2 FASTA kept them (56 seqs).
MAX_HOMOPOLYMER   <- 8          # drop if a homopolymer is longer than this

## Sequences shared by several species ####
## Automatic rule, used where neither you nor the experts decided:
##  "top" : the species with the most records (n_seq); a tie falls back to
##          "lca" among the tied species (default)
##  "lca" : cut the lineage at the lowest rank all species agree on
CONFLICT_MODE <- "top"

## Records whose epithet is "sp.", "cf.", "aff." (or no epithet) do not take
## part in an automatic decision when a named species of the same genus
## shares the sequence. "Navicula sp." + "Navicula cryptocephala" -> species.
UNNAMED_YIELD <- TRUE
UNNAMED_TOKENS <- c("sp.", "sp", "spp.", "spp", "cf.", "cf", "aff.", "aff")

## Your curation sheet (xlsx). Created from the conflict report on the first
## run if it does not exist. NULL = ignore curation, never create the file.
CURATION_FILE <- "curation_conflicts.xlsx"

## Expert choices from an earlier release: a correspondence file like
## v9_correspondence.csv from the INRAE "pipelines for metabarcoding" page.
## It needs the columns `sequence` (263 bp), `species_compromise` (the name
## the experts chose for that sequence) and the original names in a column
## `species_v<release>` (e.g. `species_v9`); that release ("v9") labels it
## in the reports.
## A choice is used only for a sequence that was already shared by several
## species in that release (so the experts really chose), and only if the
## chosen name is still among the species. NULL or a missing file = none.
EXPERT_FILE <- "v9_correspondence.csv"

## Fixes for the taxo_Adl sheet of v15.x (used only with BACKBONE = "Adl").
ADL_SUBKINGDOM_NAME <- "Diatomeae"
ADL_KINGDOM_NAME    <- "Diatomista"
ADL_EMPIRE_NAME     <- "Eukaryota"

## Compress FASTA output (.fa.gz, which DADA2 reads directly) ####
COMPRESS_FASTA <- FALSE

## Run a quick DADA2 self-assignment check at the end (needs dada2) ####
RUN_DADA2_CHECK <- TRUE


# Constants ####
# Ranks from lowest to highest, used to walk up and to order the lineage.
RANK_ORDER <- c("species", "genus", "family", "order", "subclass", "class",
                "subphylum", "phylum", "subkingdom", "kingdom", "empire")

dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
out <- function(x) file.path(outdir, x)
db_stem <- gsub(" ", "_", tools::file_path_sans_ext(basename(dbfile)))
issues <- character()  # summary of things to look at
note <- function(...) {
  msg <- paste0(...)
  issues <<- c(issues, msg)
  message("NOTE: ", msg)
}


# FUNCTIONS ###################################################################

# Normalise free-text names: trim, collapse internal whitespace.
clean_name <- function(x) str_squish(as.character(x))

# Read a taxonomy sheet into a tidy table: name / rank / parent
read_taxo_sheet <- function(path, sheet) {
  read_excel(path, sheet = sheet) %>%
    transmute(
      name   = clean_name(`taxon name`),
      # "Subclass (following Adl et al. 2019)" -> "subclass"
      rank   = str_extract(tolower(rank), "^[a-z]+"),
      parent = clean_name(`parent taxon name`)
    ) %>%
    filter(!is.na(name)) %>%
    distinct()
}

# Find the aligned rbcL column. Its name contains the alignment date, which
# changes with every release.
find_alignment_column <- function(df) {
  nm <- tolower(names(df))
  candidates <- names(df)[str_detect(nm, "sequence") &
                            str_detect(nm, "rbcl") &
                            str_detect(nm, "align")]
  if (length(candidates) == 0) stop("No aligned rbcL sequence column found.")
  if (length(candidates) > 1) {
    warning("Multiple candidate alignment columns found. Using first:\n",
            paste(candidates, collapse = ", "), call. = FALSE)
  }
  candidates[1]
}

# IUPAC-aware reverse complement
revcomp_iupac <- function(seq) {
  comp <- c(A = "T", T = "A", C = "G", G = "C", R = "Y", Y = "R", W = "W",
            S = "S", K = "M", M = "K", B = "V", V = "B", D = "H", H = "D",
            N = "N")
  paste(rev(comp[strsplit(seq, "")[[1]]]), collapse = "")
}

# Primer with degenerate bases -> regular expression
iupac_to_regex <- function(seq) {
  map <- c(R = "[AG]", Y = "[CT]", W = "[AT]", S = "[GC]", K = "[GT]",
           M = "[AC]", B = "[CGT]", D = "[AGT]", H = "[ACT]", V = "[ACG]",
           N = "[ACGT]")
  ch <- strsplit(seq, "")[[1]]
  paste(ifelse(ch %in% names(map), map[ch], ch), collapse = "")
}

# Replace primer matches in an aligned sequence with "-"
mask_primers <- function(seq, fwd_primer, rev_primer) {
  if (is.na(seq)) return(NA_character_)
  for (rx in c(iupac_to_regex(fwd_primer),
               iupac_to_regex(revcomp_iupac(rev_primer)))) {
    m <- regexpr(rx, seq)
    if (m[1] != -1) {
      len <- attr(m, "match.length")
      substr(seq, m[1], m[1] + len - 1) <- strrep("-", len)
    }
  }
  seq
}

# Detect the start/end alignment columns of the amplicon in primer-masked
# Rbcl-263bp sequences. Writes a diagnostic CSV of every boundary pair.
find_amplicon_bounds <- function(seqs, expected_length = 263,
                                 csv_path = "amplicon_bounds_diagnostics.csv") {
  first_base <- function(s) { m <- regexpr("[A-Z]", s); ifelse(m == -1, NA, m) }
  last_base  <- function(s) {
    m <- regexpr("[A-Z](?=[^A-Z]*$)", s, perl = TRUE); ifelse(m == -1, NA, m)
  }
  df <- tibble(seq_index = seq_along(seqs),
               start = first_base(seqs), end = last_base(seqs)) %>%
    filter(!is.na(start), !is.na(end)) %>%
    mutate(length = end - start + 1)
  if (nrow(df) == 0) stop("No amplicon boundaries detected in any sequence.")

  summ <- df %>%
    group_by(start, end, length) %>%
    summarise(count = n(),
              seq_indices = paste(seq_index, collapse = ";"),
              example_sequence = substr(seqs[seq_index[1]], start[1], end[1]),
              .groups = "drop") %>%
    arrange(desc(count))
  write.csv2(summ, csv_path, row.names = FALSE)

  preferred <- summ %>% filter(length == expected_length)
  if (nrow(preferred) == 0) {
    warning("No boundary pair of the expected length (", expected_length,
            " bp). Using the most frequent pair; check ", csv_path,
            call. = FALSE)
    chosen <- summ[1, ]
  } else {
    if (nrow(preferred) > 1) {
      warning("Several boundary pairs of the expected length. Using the most",
              " frequent; check ", csv_path, call. = FALSE)
    }
    chosen <- preferred[1, ]
  }
  list(start = chosen$start, end = chosen$end,
       length = chosen$length, count = chosen$count)
}

# Gap profile of a trimmed (aligned) window
gap_metrics <- function(seqs) {
  lead  <- nchar(str_extract(seqs, "^-*"))
  trail <- nchar(str_extract(seqs, "-*$"))
  n     <- str_count(seqs, "-")
  tibble(n_gaps = n,
         pct_gaps = round(100 * n / nchar(seqs), 2),
         gap_at_start = lead,
         gap_at_end = trail,
         gaps_internal = n - lead - trail)
}

# Longest homopolymer run in each sequence
max_homopolymer <- function(seqs) {
  vapply(strsplit(seqs, ""), function(ch) {
    if (length(ch) == 0) return(0L)
    max(rle(ch)$lengths)
  }, integer(1))
}

# Lineage of one taxon, walking up the parent chain.
# `sheets` is a named list of taxonomy tables, in order of priority: the
# parent is taken from the first sheet that has the taxon with a non-NA
# parent. The parent's rank is read from the first sheet that lists it at a
# rank above the current one. A parent listed only at a rank that is not
# above the current one (taxo_RCM labels classes as "family") is relabelled
# "class" when the child is an order or subclass.
# Returns a named character vector rank -> name, plus attribute "problems".
walk_lineage <- function(taxon, start_rank, sheets, max_steps = 15) {
  lin <- setNames(taxon, start_rank)
  problems <- character()
  cur <- taxon; cur_rank <- start_rank
  for (step in seq_len(max_steps)) {
    cur_i <- match(cur_rank, RANK_ORDER)
    parent <- NA_character_
    for (s in sheets) {
      hit <- s[tolower(s$name) == tolower(cur) & !is.na(s$parent), ]
      if (nrow(hit) == 0) next
      same_rank <- hit[hit$rank %in% cur_rank, ]
      if (nrow(same_rank) > 0) hit <- same_rank
      if (n_distinct(hit$parent) > 1) {
        problems <- c(problems, sprintf("%s '%s' has several parents: %s (first used)",
                                        cur_rank, cur, paste(unique(hit$parent), collapse = " | ")))
      }
      parent <- hit$parent[1]
      break
    }
    if (is.na(parent)) break

    p_rank <- NA_character_
    for (s in sheets) {
      r <- unique(s$rank[tolower(s$name) == tolower(parent)])
      r <- r[!is.na(r)]
      if (length(r) == 0) next
      above <- r[match(r, RANK_ORDER) > cur_i]
      if (length(above) > 0) {
        p_rank <- above[which.min(match(above, RANK_ORDER))]
      } else if (cur_rank %in% c("order", "subclass")) {
        p_rank <- "class"
      } else {
        problems <- c(problems, sprintf("parent '%s' of %s '%s' is ranked '%s' (not above)",
                                        parent, cur_rank, cur, paste(r, collapse = "/")))
      }
      break
    }
    if (is.na(p_rank)) {
      problems <- c(problems, sprintf("rank of '%s' (parent of '%s') unknown", parent, cur))
      break
    }
    if (p_rank %in% names(lin)) {
      problems <- c(problems, sprintf("rank '%s' met twice above '%s'", p_rank, taxon))
      break
    }
    lin[p_rank] <- parent
    cur <- parent; cur_rank <- p_rank
  }
  attr(lin, "problems") <- problems
  lin
}

# Lowest-common-ancestor cut of a set of lineages (rows = species,
# cols = ranks). Ranks below the first disagreement become NA.
lca_lineage <- function(m) {
  m <- as.matrix(m)
  out <- m[1, ]
  if (nrow(m) == 1) return(out)
  agree <- apply(m, 2, function(x) length(unique(x)) == 1)
  first_bad <- which(!agree)[1]
  if (!is.na(first_bad)) out[first_bad:length(out)] <- NA
  out
}

# Lowest rank with a name: "Navicula cryptocephala (Species)", "Naviculaceae (Family)"
result_label <- function(lin, include = TRUE) {
  if (!include) return("not in FASTA")
  k <- if (anyNA(lin)) which(is.na(lin))[1] - 1 else length(lin)
  if (k == 0) return("unassigned")
  sprintf("%s (%s)", lin[[k]], names(lin)[k])
}

# Epithet missing or "sp.", "cf.", "aff." ...
is_unnamed <- function(species) {
  ep <- tolower(word(species, 2))
  is.na(ep) | ep %in% UNNAMED_TOKENS
}

# Compare species names loosely: case, "_", "cf." and "aff." ignored
norm_name <- function(x) str_squish(gsub("\\b(cf|aff)\\. ", "", gsub("_", " ", tolower(x))))
# Compare species names strictly: only case and "_" ignored
key_name <- function(x) str_squish(gsub("_", " ", tolower(x)))

fmt_list <- function(x) paste(x, collapse = ", ")

# Resolve one shared sequence. `d` has one row per species with columns
# Species, n_seq, complete, Genus, the RANKS, decision (your input),
# exp_choice (expert choice, NA if none). Returns the lineage, whether the
# sequence goes into the FASTA, the role of each row, and one sentence that
# explains the result.
resolve_group <- function(d) {
  n <- nrow(d)
  role <- rep("", n)
  lin_of <- function(rows) lca_lineage(as.matrix(d[rows, RANKS, drop = FALSE]))
  lab <- function(l) result_label(l)

  # c. automatic rule on the rows in `cand`
  auto <- function(cand, prefix) {
    msg <- character()
    if (UNNAMED_YIELD) {
      un <- is_unnamed(d$Species)
      y <- cand & un & d$Genus %in% na.omit(d$Genus[cand & !un])
      if (any(y)) {
        role[y] <<- "yields to named congener"
        msg <- "sp./cf./aff. records yield to named congeners"
        cand <- cand & !y
      }
    }
    w <- tapply(d$n_seq[cand], d$Species[cand], sum)
    if (sum(cand) == 1) {
      role[cand] <<- "used"
      msg <- c(msg, sprintf("only %s is left", d$Species[cand]))
    } else if (CONFLICT_MODE == "top") {
      best <- names(w)[w == max(w)]
      win <- cand & d$Species %in% best
      role[cand & !win] <<- "fewer records"
      if (length(best) == 1) {
        role[win] <<- "most records"
        msg <- c(msg, sprintf("%s has the most records (%d of %d)", best, max(w), sum(w)))
      } else {
        role[win] <<- "tie for most records"
        msg <- c(msg, sprintf("tie between %s, so their common rank", fmt_list(best)))
      }
      cand <- win
    } else {
      role[cand] <<- "used"
      msg <- c(msg, "common rank of the remaining species")
    }
    list(rows = cand, why = paste0(prefix, paste(msg, collapse = "; ")))
  }

  dec <- d$decision
  if (any(!is.na(dec))) {
    # a. your input
    role[dec %in% "drop"] <- "dropped by you"
    cand <- !(dec %in% "drop")
    if (any(dec %in% "keep")) {
      role[cand & !(dec %in% "keep")] <- "not kept"
      cand <- dec %in% "keep"
      role[cand] <- "kept by you"
      why <- if (sum(cand) == 1) sprintf("You kept %s", d$Species[cand])
             else sprintf("You kept %s, so their common rank", fmt_list(d$Species[cand]))
      r <- list(rows = cand, why = why)
    } else if (!any(cand)) {
      r <- list(rows = cand, why = "You dropped every record, so the sequence is left out")
    } else {
      r <- auto(cand, sprintf("You dropped %s; then automatic: ", fmt_list(d$Species[!cand])))
    }
    source <- "you"
  } else if (any(!is.na(d$exp_choice))) {
    # b. expert choice of an earlier release
    hit <- norm_name(d$Species) == norm_name(d$exp_choice)
    if (sum(hit) > 1) {  # e.g. "X" and "X cf." both match: prefer the exact name
      exact <- hit & key_name(d$Species) == key_name(d$exp_choice)
      hit <- if (any(exact)) exact else seq_len(n) == which(hit)[which.max(d$n_seq[hit])]
    }
    role[hit] <- sprintf("chosen by experts (%s)", expert_label)
    role[!hit] <- sprintf("not chosen by experts (%s)", expert_label)
    r <- list(rows = hit, why = sprintf("Experts chose %s (%s)", d$exp_choice[1], expert_label))
    source <- "experts"
  } else {
    r <- auto(rep(TRUE, n), sprintf("Automatic (%s): ", CONFLICT_MODE))
    source <- "auto"
  }
  lin <- if (any(r$rows)) lin_of(r$rows) else setNames(rep(NA_character_, length(RANKS)), RANKS)
  include <- any(r$rows) && all(d$complete[r$rows])
  list(lineage = lin, include = include, role = role, source = source,
       why = r$why, result = result_label(lin, include))
}

# Expert correspondence file: species of each 263 bp sequence in that
# release, and the experts' choice.
read_expert <- function(path) {
  empty <- tibble(seq_trim = character(), exp_species = list(), exp_choice = character())
  if (is.null(path)) return(empty)
  if (!file.exists(path)) {
    note("EXPERT_FILE '", path, "' not found; no expert choices used.")
    return(empty)
  }
  x <- read.csv(path, colClasses = "character", check.names = FALSE)
  sp_col <- grep("^species_v[0-9.]+$", names(x), value = TRUE)[1]
  if (!all(c("sequence", "species_compromise") %in% names(x)) || is.na(sp_col)) {
    stop(path, ": needs the columns 'sequence', 'species_compromise' and the original",
         " names in 'species_v<release>' (e.g. 'species_v9'). Columns found: ",
         paste(names(x), collapse = ", "))
  }
  expert_label <<- sub("^species_", "", sp_col)
  x %>%
    transmute(seq_trim = toupper(gsub("[^A-Za-z]", "", sequence)),
              sp = clean_name(gsub("_", " ", .data[[sp_col]])),
              choice = clean_name(gsub("_", " ", species_compromise))) %>%
    filter(seq_trim != "") %>%
    group_by(seq_trim) %>%
    summarise(exp_species = list(sort(unique(sp))), exp_choice = dplyr::first(choice), .groups = "drop")
}

# One sentence comparing the species of a sequence now and in the expert file
compare_expert <- function(now, old) {
  if (is.null(old)) return(sprintf("not in %s", expert_label))
  added <- now[!key_name(now) %in% key_name(old)]
  gone  <- old[!key_name(old) %in% key_name(now)]
  if (length(added) == 0 && length(gone) == 0) return(sprintf("same species as in %s", expert_label))
  if (length(old) == 1) return(sprintf("%s had only %s", expert_label, old))
  paste(c(if (length(added)) sprintf("new since %s: %s", expert_label, fmt_list(added)),
          if (length(gone)) sprintf("%s also had: %s", expert_label, fmt_list(gone))), collapse = "; ")
}

# Read the user's curation sheet. Returns one row per (sequence, species).
read_curation <- function(path) {
  empty <- tibble(seq_trim = character(), Species = character(),
                  decision = character(), comment = character())
  if (is.null(path) || !file.exists(path)) return(empty)
  x <- read_excel(path, sheet = "conflicts", col_types = "text")
  if (!all(c("sequence", "Species") %in% names(x))) {
    stop(path, ": sheet 'conflicts' needs the columns 'sequence' and 'Species'.")
  }
  if ("group_mode" %in% names(x) && any(!is.na(x$group_mode))) {
    note("Curation sheet: the column 'group_mode' is no longer used and was ignored.")
  }
  for (cl in c("decision", "comment")) if (!cl %in% names(x)) x[[cl]] <- NA_character_
  # Sheets made by an earlier version of this script pre-filled the expert
  # choices as "keep" (input_from = "expert"). Those are not your input.
  if ("input_from" %in% names(x)) {
    pre <- x$input_from %in% "expert"
    if (any(pre)) {
      note("Curation sheet: ", sum(pre), " 'keep' pre-filled from the expert file by an earlier",
           " version of this script ignored (expert choices are now applied separately).")
      x$decision[pre] <- NA
    }
  }
  x <- x %>%
    transmute(seq_trim = toupper(gsub("[^A-Za-z]", "", sequence)),
              Species  = clean_name(Species),
              decision = na_if(tolower(str_squish(decision)), ""),
              comment) %>%
    filter(!is.na(seq_trim), seq_trim != "") %>%
    distinct(seq_trim, Species, .keep_all = TRUE)
  bad <- !is.na(x$decision) & !x$decision %in% c("keep", "drop")
  if (any(bad)) {
    note("Curation sheet: ", sum(bad), " decision(s) other than keep/drop ignored: ",
         fmt_list(unique(x$decision[bad])))
    x$decision[bad] <- NA
  }
  x
}

# Write the conflict / curation workbook.
write_curation_sheet <- function(rep, unused, path) {
  has_expert <- "expert_comparison" %in% names(rep)
  wb <- createWorkbook()
  addWorksheet(wb, "conflicts")
  addWorksheet(wb, "how_to")
  if (nrow(unused) > 0) addWorksheet(wb, "unused_input")
  addWorksheet(wb, "lists", visible = FALSE)
  writeData(wb, "lists", c("keep", "drop"), startCol = 1, colNames = FALSE)

  hdr <- createStyle(textDecoration = "bold", fgFill = "#D9D9D9",
                     border = "bottom", wrapText = TRUE, valign = "top")
  writeData(wb, "conflicts", rep, headerStyle = hdr, keepNA = FALSE)
  n <- nrow(rep); rows <- seq_len(n) + 1
  in_cols <- match(c("decision", "comment"), names(rep))
  odd <- which(rep$group %% 2 == 1) + 1
  if (length(odd) > 0) {
    addStyle(wb, "conflicts", createStyle(fgFill = "#EAF1FB"), rows = odd,
             cols = seq_along(rep), gridExpand = TRUE)
  }
  addStyle(wb, "conflicts", createStyle(fgFill = "#FFF2CC", border = "TopBottomLeftRight",
                                         borderColour = "#BF9000"),
           rows = rows, cols = in_cols, gridExpand = TRUE)
  addStyle(wb, "conflicts", createStyle(fgFill = "#FFD966", textDecoration = "bold",
                                         border = "bottom", wrapText = TRUE, valign = "top"),
           rows = 1, cols = in_cols)
  if (n > 0) suppressWarnings({  # openxlsx 4.2.5 warns spuriously here
    dataValidation(wb, "conflicts", cols = in_cols[1], rows = rows, type = "list",
                   value = "'lists'!$A$1:$A$2")
  })
  freezePane(wb, "conflicts", firstActiveRow = 2, firstActiveCol = match("Species", names(rep)) + 1)
  addFilter(wb, "conflicts", rows = 1, cols = seq_along(rep))
  widths <- c(group = 7, decision = 10, comment = 25, Species = 34, n_seq = 7,
              role = 24, result = 32, why = 55, expert_comparison = 40, conflict_rank = 11,
              seq_ids = 22, sequence = 30)
  setColWidths(wb, "conflicts", cols = seq_along(rep),
               widths = ifelse(names(rep) %in% names(widths), widths[names(rep)], 18))

  writeData(wb, "how_to", c(
    "HOW TO USE THIS SHEET",
    "",
    "Each group (same 'group' number) is one 263 bp sequence found in records of several species.",
    "Each row is one of those species. The worst conflicts (highest rank) come first.",
    "'why' says how the group was resolved, 'result' is the name that goes into the FASTA,",
    "'role' says what happened to each row.",
    "",
    "A group is resolved by the first rule that applies:",
    "  1. Your input in 'decision'.",
    if (has_expert) c(
      sprintf("  2. The expert choice of an earlier release (here %s), if that release already had", expert_label),
      "     this sequence in several species and the chosen name is still one of them.")
    else "  2. (no expert file was given)",
    "  3. Automatic: sp./cf./aff. records yield to a named species of the same genus,",
    "     then the species with the most records wins (CONFLICT_MODE 'top'; a tie gives the",
    "     common rank of the tied species) or the common rank of all (CONFLICT_MODE 'lca').",
    "",
    "decision (yellow, per row; leave empty where you agree):",
    "  keep - this species is right. Only the rows marked keep are used.",
    "         One keep = that species. Several keeps = the lowest rank they share",
    "         (e.g. two Navicula species give Navicula).",
    "  drop - this record is wrong for this sequence (e.g. misidentified). The other rows",
    "         are then resolved automatically (rule 3; the expert choice is not used).",
    "         Dropping every row leaves the sequence out of the FASTA.",
    "comment (yellow): free text, kept from run to run.",
    "",
    if (has_expert) c(
      sprintf("'expert_comparison' compares the species of this sequence with %s (EXPERT_FILE):", expert_label),
      sprintf("  'same species as in %s', 'new since %s: ...', '%s had only ...', 'not in %s'.",
              expert_label, expert_label, expert_label, expert_label),
      "  Groups that are new or changed since then are the ones the experts did not see."),
    "",
    "Your input is matched by sequence + species name. Keep the 'sequence' and 'Species' columns",
    "as they are. Input that no longer matches a conflict (e.g. the record was corrected in a new",
    "release) is listed in the 'unused_input' sheet of the report.",
    "",
    "After a run, the report in the output folder carries all your input over; save it as your",
    "curation file to also get the conflicts of a new release."), colNames = FALSE)
  setColWidths(wb, "how_to", cols = 1, widths = 110)
  addStyle(wb, "how_to", createStyle(textDecoration = "bold"), rows = 1, cols = 1)
  if (nrow(unused) > 0) writeData(wb, "unused_input", unused, headerStyle = hdr)
  saveWorkbook(wb, path, overwrite = TRUE)
}

# Header "Rank1;Rank2;...;Species;" (truncated at the first NA)
tax_string <- function(lineage_df, ranks) {
  apply(as.matrix(lineage_df[, ranks]), 1, function(x) {
    x <- x[seq_len(if (anyNA(x)) which(is.na(x))[1] - 1 else length(x))]
    paste0(paste(x, collapse = ";"), ";")
  })
}

# Taxa with more than one parent path in the output (should not happen)
check_tree <- function(lineage_df, ranks) {
  map_dfr(2:length(ranks), function(i) {
    lineage_df %>%
      filter(!is.na(.data[[ranks[i]]])) %>%
      transmute(rank = ranks[i], taxon = .data[[ranks[i]]],
                parent_path = do.call(paste, c(across(all_of(ranks[1:(i - 1)])), sep = ";"))) %>%
      distinct() %>%
      group_by(rank, taxon) %>%
      filter(n() > 1) %>%
      ungroup()
  })
}


# 1. IMPORT ###################################################################

sheets_avail <- excel_sheets(dbfile)
seq_info <- read_excel(dbfile, sheet = "sequences_info", guess_max = 1e5)
taxo_RCM <- read_taxo_sheet(dbfile, "taxo_RCM")
taxo_Adl <- if ("taxo_Adl" %in% sheets_avail) read_taxo_sheet(dbfile, "taxo_Adl") else NULL
taxo_Koc <- if ("taxo_Kociolek" %in% sheets_avail) read_taxo_sheet(dbfile, "taxo_Kociolek") else NULL

if (BACKBONE == "auto") BACKBONE <- if (!is.null(taxo_Koc)) "Kociolek" else "RCM"
if (BACKBONE == "Kociolek" && is.null(taxo_Koc)) stop("No taxo_Kociolek sheet in this release.")
if (BACKBONE == "Adl" && is.null(taxo_Adl)) stop("No taxo_Adl sheet in this release (removed in v16.3).")
message("Taxonomic backbone: ", BACKBONE)

seq_col <- find_alignment_column(seq_info)
message("Alignment column: ", seq_col)

seq_info <- seq_info %>%
  mutate(Species = clean_name(Species),
         `Amplified region` = clean_name(`Amplified region`))

region_lc <- tolower(seq_info$`Amplified region`)
is_263  <- region_lc == REGION_263
is_rbcl <- region_lc %in% RBCL_REGIONS
message("Sequences by 'Amplified region' used: ",
        paste(names(table(seq_info$`Amplified region`[is_rbcl])),
              table(seq_info$`Amplified region`[is_rbcl]), sep = " = ", collapse = ", "))


# 2. VERSION-SPECIFIC FIXES OF THE TAXONOMY SHEETS ############################
# Each block checks whether the problem exists before changing anything.

if (BACKBONE == "Adl") {
  ## 2a. Families in taxo_RCM missing from taxo_Adl (v15.x: Radialiplicataceae)
  missing_fam <- taxo_RCM %>%
    filter(rank == "family",
           !tolower(name) %in% tolower(taxo_Adl$name[taxo_Adl$rank == "family"]),
           tolower(parent) %in% tolower(taxo_Adl$name[taxo_Adl$rank == "order"]))
  if (nrow(missing_fam) > 0) {
    taxo_Adl <- bind_rows(taxo_Adl, missing_fam)
    note("Copied famil(y/ies) from taxo_RCM to taxo_Adl: ", paste(missing_fam$name, collapse = ", "))
  }
  ## 2b-d. Unnamed subkingdom and missing parents (v15.2, v15.3)
  raw_adl <- read_excel(dbfile, sheet = "taxo_Adl") %>%
    transmute(name = clean_name(`taxon name`), rank = str_extract(tolower(rank), "^[a-z]+"),
              parent = clean_name(`parent taxon name`))
  if (any(raw_adl$rank == "subkingdom" & is.na(raw_adl$name), na.rm = TRUE)) {
    taxo_Adl <- bind_rows(taxo_Adl, tibble(name = ADL_SUBKINGDOM_NAME, rank = "subkingdom",
                                           parent = ADL_KINGDOM_NAME))
    note("taxo_Adl: subkingdom row had no name; set to '", ADL_SUBKINGDOM_NAME, "'.")
  }
  sp_na <- taxo_Adl$rank == "subphylum" & is.na(taxo_Adl$parent)
  if (any(sp_na)) {
    taxo_Adl$parent[sp_na] <- ADL_SUBKINGDOM_NAME
    note("taxo_Adl: ", sum(sp_na), " subphyla had no parent; set to '", ADL_SUBKINGDOM_NAME, "'.")
  }
  taxo_Adl <- distinct(taxo_Adl)
}

## 2e. Species spelling: align with the taxonomy sheets where only case differs
known_species <- unique(c(taxo_RCM$name[taxo_RCM$rank == "species"],
                          taxo_Koc$name[taxo_Koc$rank == "species"]))
canon <- setNames(known_species, tolower(known_species))
canon <- canon[!duplicated(names(canon))]
fix_case <- !is.na(seq_info$Species) & !(seq_info$Species %in% known_species) &
  tolower(seq_info$Species) %in% names(canon)
if (any(fix_case)) {
  note("Species names fixed for case: ",
       paste(unique(paste0(seq_info$Species[fix_case], " -> ",
                           canon[tolower(seq_info$Species[fix_case])])), collapse = "; "))
  seq_info$Species[fix_case] <- canon[tolower(seq_info$Species[fix_case])]
}


# 3. LOCATE THE 263 bp FRAGMENT ###############################################

if (is.null(BOUNDS_OVERRIDE)) {
  seqs_masked <- vapply(seq_info[[seq_col]][is_263], mask_primers, character(1),
                        fwd_primer = F_PRIMER, rev_primer = R_PRIMER,
                        USE.NAMES = FALSE)
  bounds <- find_amplicon_bounds(seqs_masked, EXPECTED_LENGTH,
                                 out("amplicon_bounds_diagnostics.csv"))
} else {
  bounds <- list(start = BOUNDS_OVERRIDE[["start"]], end = BOUNDS_OVERRIDE[["end"]],
                 length = BOUNDS_OVERRIDE[["end"]] - BOUNDS_OVERRIDE[["start"]] + 1,
                 count = NA)
}
message(sprintf("Fragment = alignment columns %d-%d (%d columns; supported by %s Rbcl-263bp seqs)",
                bounds$start, bounds$end, bounds$length, bounds$count))


# 4. EXTRACT AND FILTER #######################################################

seqs_trimmed <- seq_info[is_rbcl, ] %>%
  filter(!is.na(.data[[seq_col]]), nchar(.data[[seq_col]]) >= bounds$end) %>%
  transmute(seq_id  = as.character(`Sequence ID`),
            region  = `Amplified region`,
            Species,
            Genus_from_name = word(Species, 1),
            seq_aln = toupper(substr(.data[[seq_col]], bounds$start, bounds$end))) %>%
  bind_cols(gap_metrics(.$seq_aln)) %>%
  mutate(seq_trim  = gsub("-", "", seq_aln),
         len       = nchar(seq_trim),
         iupac     = str_detect(seq_trim, "[^ACGT]"),
         homopol   = max_homopolymer(seq_trim))

seqs_trimmed <- seqs_trimmed %>%
  mutate(fail_reason = case_when(
    len == 0                                    ~ "no data in window",
    gap_at_start > 0 | gap_at_end > 0           ~ "incomplete (terminal gaps)",
    gaps_internal > 0 & !KEEP_INFRAME_DELETIONS ~ "internal gaps",
    gaps_internal > 0 & gaps_internal %% 3 != 0 ~ "internal gaps (frameshift)",
    DROP_IUPAC & iupac                          ~ "IUPAC ambiguity code",
    homopol > MAX_HOMOPOLYMER                   ~ "homopolymer",
    TRUE ~ NA_character_))

seqs_ok  <- seqs_trimmed %>% filter(is.na(fail_reason))
seqs_bad <- seqs_trimmed %>% filter(!is.na(fail_reason))

message("Filtering of ", nrow(seqs_trimmed), " aligned rbcL sequences:")
print(table(coalesce(seqs_trimmed$fail_reason, "kept")))

## Reports on what was lost ####
write.csv2(seqs_bad %>% select(seq_id, region, Species, fail_reason, n_gaps,
                               pct_gaps, gap_at_start, gap_at_end, gaps_internal,
                               len, seq_aln),
           out("report_removed_sequences.csv"), row.names = FALSE)

species_dropped <- setdiff(unique(seqs_trimmed$Species), unique(seqs_ok$Species))
genus_dropped   <- setdiff(unique(seqs_trimmed$Genus_from_name), unique(seqs_ok$Genus_from_name))

write.csv2(seqs_bad %>% filter(Species %in% species_dropped) %>% arrange(Species) %>%
             select(Species, seq_id, fail_reason, n_gaps, gap_at_start, gap_at_end,
                    gaps_internal, seq_aln),
           out("report_dropped_species.csv"), row.names = FALSE)

genus_retention <- seqs_trimmed %>%
  group_by(Genus = Genus_from_name) %>%
  summarise(n_seq_before     = n(),
            n_seq_after      = sum(is.na(fail_reason)),
            n_species_before = n_distinct(Species),
            n_species_after  = n_distinct(Species[is.na(fail_reason)]),
            .groups = "drop") %>%
  mutate(genus_fully_dropped = n_seq_after == 0)
write.csv2(genus_retention, out("report_genus_retention.csv"), row.names = FALSE)

if (length(species_dropped) > 0) {
  note(length(species_dropped), " species and ", length(genus_dropped),
       " genera lost entirely in sequence filtering (report_dropped_species.csv,",
       " report_genus_retention.csv). Genera lost: ",
       paste(sort(genus_dropped), collapse = ", "))
}


# 5. LINEAGE OF EACH SPECIES ##################################################

if (BACKBONE == "Adl") {
  # species -> genus -> family from taxo_RCM, family -> kingdom from taxo_Adl
  sheets <- list(Adl = taxo_Adl, RCM = taxo_RCM)
  OUT_RANKS <- c(Empire = "empire", Kingdom = "kingdom", Subkingdom = "subkingdom",
                 Subphylum = "subphylum", Class = "class", Subclass = "subclass",
                 Order = "order", Family = "family", Genus = "genus", Species = "species")
} else if (BACKBONE == "Kociolek") {
  sheets <- list(Kociolek = taxo_Koc, RCM = taxo_RCM)
  OUT_RANKS <- c(Kingdom = "kingdom", Subkingdom = "subkingdom", Phylum = "phylum",
                 Class = "class", Order = "order", Family = "family",
                 Genus = "genus", Species = "species")
} else {
  sheets <- list(RCM = taxo_RCM)
  OUT_RANKS <- c(Kingdom = "kingdom", Subkingdom = "subkingdom", Phylum = "phylum",
                 Class = "class", Order = "order", Family = "family",
                 Genus = "genus", Species = "species")
}
RANKS <- names(OUT_RANKS)

# With Adl, species/genus links come from taxo_RCM (taxo_Adl starts at family)
walk_sheets <- function(sp) {
  if (BACKBONE == "Adl") {
    l1 <- walk_lineage(sp, "species", list(RCM = taxo_RCM), max_steps = 2)
    fam <- l1["family"]
    if (is.na(fam)) return(l1)
    l2 <- walk_lineage(fam, "family", sheets)
    lin <- c(l1, l2[names(l2) != "family"])
    attr(lin, "problems") <- c(attr(l1, "problems"), attr(l2, "problems"))
    lin
  } else {
    walk_lineage(sp, "species", sheets)
  }
}

species_list <- sort(unique(seqs_ok$Species))
walks <- lapply(species_list, walk_sheets)

lineages <- map_dfr(walks, function(l) as_tibble(as.list(setNames(unname(l[OUT_RANKS]), RANKS))))
lineages$Species <- species_list
if (BACKBONE == "Adl") lineages$Empire <- ADL_EMPIRE_NAME

lineage_problems <- tibble(Species = rep(species_list, lengths(lapply(walks, attr, "problems"))),
                           problem = unlist(lapply(walks, attr, "problems")))

# Species not found at all: genus from the first word of the name, then retry
no_genus <- is.na(lineages$Genus)
if (any(no_genus)) {
  note(sum(no_genus), " species not in the taxonomy sheets; genus taken from the name: ",
       paste(lineages$Species[no_genus], collapse = ", "))
  for (i in which(no_genus)) {
    g <- word(lineages$Species[i], 1)
    l <- walk_lineage(g, "genus", if (BACKBONE == "Adl") list(RCM = taxo_RCM) else sheets)
    if (BACKBONE == "Adl" && !is.na(l["family"])) {
      l <- c(l, walk_lineage(l["family"], "family", sheets)[-1])
    }
    for (r in RANKS[RANKS != "Species"]) {
      if (!is.na(l[OUT_RANKS[[r]]])) lineages[[r]][i] <- l[OUT_RANKS[[r]]]
    }
  }
}

# Missing intermediate ranks (a lineage that skips e.g. Subclass) are filled
# with "<next higher taxon>_X", as in PR2. Missing top ranks = incomplete.
fill_x <- 0
for (i in seq_len(nrow(lineages))) {
  v <- unlist(lineages[i, RANKS])
  known <- which(!is.na(v))
  if (length(known) == 0 || known[1] != 1) next
  for (j in seq_along(v)) {
    if (is.na(v[j]) && any(known > j)) { v[j] <- paste0(v[j - 1], "_X"); fill_x <- fill_x + 1 }
  }
  lineages[i, RANKS] <- as.list(v)
}
if (fill_x > 0) note(fill_x, " missing intermediate rank(s) filled with '<higher taxon>_X'.")

lineages$complete <- complete.cases(lineages[, RANKS])
if (any(!lineages$complete) || nrow(lineage_problems) > 0) {
  rep_df <- lineages %>% filter(!complete) %>% select(all_of(RANKS)) %>%
    mutate(problem = "incomplete lineage (left out of taxonomy FASTA)") %>%
    bind_rows(lineage_problems %>% left_join(lineages %>% select(all_of(RANKS)), by = "Species"))
  write.csv2(rep_df, out("taxonomic_linking_issues.csv"), row.names = FALSE)
  note(sum(!lineages$complete), " species with incomplete lineage (left out of the taxonomy",
       " FASTA); ", n_distinct(lineage_problems$problem),
       " distinct problem(s) while walking the backbone (taxonomic_linking_issues.csv): ",
       paste(head(unique(lineage_problems$problem), 5), collapse = "; "))
}

# Species whose first word differs from the genus in the backbone: the
# FASTA header then has e.g. "...;Staurosira;Pseudostaurosira brevistriata;".
genus_mismatch <- lineages %>%
  filter(!is.na(Genus), word(Species, 1) != Genus) %>%
  select(Species, Genus_in_backbone = Genus)
if (nrow(genus_mismatch) > 0) {
  write.csv2(genus_mismatch, out("report_genus_name_mismatch.csv"), row.names = FALSE)
  note(nrow(genus_mismatch), " species name(s) whose genus differs from the backbone",
       " (report_genus_name_mismatch.csv): ",
       paste0(head(genus_mismatch$Species, 10), " [", head(genus_mismatch$Genus_in_backbone, 10), "]",
              collapse = "; "))
}

# Names that differ only by case, spaces, "_" or "." are probably duplicates
near_dup <- tibble(Species = unique(seqs_ok$Species)) %>%
  mutate(key = gsub("[ _.]", "", tolower(Species))) %>%
  group_by(key) %>% filter(n() > 1) %>% ungroup()
if (nrow(near_dup) > 0) {
  write.csv2(near_dup, out("report_near_duplicate_species_names.csv"), row.names = FALSE)
  note("Possibly duplicated species names (report_near_duplicate_species_names.csv): ",
       paste(near_dup$Species, collapse = " | "))
}


# 6. DEREPLICATE AND RESOLVE SHARED SEQUENCES #################################

seq_species <- seqs_ok %>%
  group_by(seq_trim, Species) %>%
  summarise(n_seq = n(), seq_ids = paste(seq_id, collapse = ","), .groups = "drop") %>%
  left_join(lineages, by = "Species") %>%
  group_by(seq_trim) %>%
  mutate(n_species = n()) %>%
  ungroup()

## Your input from the curation sheet ####
curation <- read_curation(CURATION_FILE)
seq_species <- seq_species %>%
  left_join(curation %>% select(seq_trim, Species, decision, comment),
            by = c("seq_trim", "Species"))
if (nrow(curation) > 0) {
  message("Curation sheet: ", CURATION_FILE, " (", sum(!is.na(curation$decision)), " decisions)")
}

## Expert file: species of the same sequence in that release, and the expert choice ####
expert_label <- "expert file"  # set to e.g. "v9" by read_expert()
expert <- read_expert(EXPERT_FILE)
seq_species <- seq_species %>% left_join(expert, by = "seq_trim")

## Single-species sequences: lineage as is ####
single <- seq_species %>%
  filter(n_species == 1) %>%
  transmute(seq_trim, Species_all = Species, n_species, n_seq,
            include = complete, source = "single", why = "one species",
            across(all_of(RANKS)))

## Shared sequences: resolve each one ####
amb <- seq_species %>% filter(n_species > 1)
amb_seqs <- unique(amb$seq_trim)
amb_split <- split(amb, amb$seq_trim)[amb_seqs]
amb_split <- lapply(amb_split, function(d) {
  old <- d$exp_species[[1]]
  d$expert_comparison <- compare_expert(d$Species, old)
  # the expert choice counts only if that release had a conflict and the name is still there
  ok <- length(old) > 1 && any(norm_name(d$Species) == norm_name(d$exp_choice[1]), na.rm = TRUE)
  if (!ok) d$exp_choice <- NA_character_
  d
})
res <- lapply(amb_split, resolve_group)

shared <- tibble(
  seq_trim    = amb_seqs,
  Species_all = map_chr(amb_split, ~ paste(.x$Species[order(-.x$n_seq)], collapse = " | ")),
  n_species   = map_int(amb_split, nrow),
  n_seq       = map_int(amb_split, ~ sum(.x$n_seq)),
  include     = map_lgl(res, "include"),
  source      = map_chr(res, "source"),
  why         = map_chr(res, "why")) %>%
  bind_cols(map_dfr(res, ~ as_tibble(as.list(.x$lineage))))

derep <- bind_rows(single, shared) %>% arrange(seq_trim)
depth <- apply(as.matrix(derep[, RANKS]), 1,
               function(x) if (anyNA(x)) which(is.na(x))[1] - 1 else length(x))
derep$resolved_to <- ifelse(depth > 0, RANKS[pmax(depth, 1)], "none")
derep$ref_id <- sprintf("ref%04d", seq_len(nrow(derep)))

message(sprintf("%d unique sequences; %d shared by >1 species. Rank they resolve to:",
                nrow(derep), length(amb_seqs)))
print(table(factor(derep$resolved_to[derep$n_species > 1], levels = rev(c("none", RANKS)))))
message("Resolved by: ", paste(names(table(shared$source)), table(shared$source),
                               sep = " = ", collapse = ", "))

## Conflict report = curation sheet ####
if (length(amb_seqs) > 0) {
  lca_rank <- map_chr(amb_split, function(d) {
    l <- lca_lineage(as.matrix(d[, RANKS]))
    k <- if (anyNA(l)) which(is.na(l))[1] - 1 else length(l)
    if (k == 0) "none" else RANKS[k]
  })
  # Worst conflicts (highest rank of disagreement) first
  grp_order <- order(match(lca_rank, RANKS), map_chr(amb_split, ~ .x$Species[which.max(.x$n_seq)]))

  conflict_report <- map_dfr(grp_order, function(g) {
    d <- amb_split[[g]]; r <- res[[g]]
    tibble(group = match(g, grp_order),
           decision = d$decision, comment = d$comment,
           Species = d$Species, n_seq = d$n_seq,
           role = r$role, result = r$result, why = r$why,
           expert_comparison = d$expert_comparison,
           conflict_rank = lca_rank[[g]]) %>%
      bind_cols(d[, rev(RANKS[-length(RANKS)])]) %>%
      mutate(seq_ids = d$seq_ids, sequence = d$seq_trim) %>%
      arrange(desc(n_seq))
  })
  if (nrow(expert) == 0) conflict_report$expert_comparison <- NULL

  unused_input <- curation %>%
    filter(!is.na(decision) | !is.na(comment)) %>%
    anti_join(amb, by = c("seq_trim", "Species")) %>%
    dplyr::rename(sequence = seq_trim)
  if (nrow(unused_input) > 0) {
    note(nrow(unused_input), " row(s) of curation input match no current conflict",
         " (sheet 'unused_input' of the conflict report).")
  }

  f_rep <- out("report_sequence_species_conflicts.xlsx")
  write_curation_sheet(conflict_report, unused_input, f_rep)
  if (!is.null(CURATION_FILE) && !file.exists(CURATION_FILE)) {
    file.copy(f_rep, CURATION_FILE)
    note("Created the curation sheet ", CURATION_FILE,
         ": write keep/drop in the yellow column where needed and run the script again.")
  }

  deep <- shared %>% filter(coalesce(match(lca_rank, RANKS), 0L) < match("Family", RANKS))
  note(length(amb_seqs), " sequences are shared by >1 species (report_sequence_species_conflicts.xlsx); ",
       nrow(deep), " of them across families or higher ranks (likely misidentified records): ",
       paste(head(deep$Species_all, 10), collapse = " || "))
  ec <- map_chr(amb_split, ~ .x$expert_comparison[1])
  if (nrow(expert) > 0) {
    same <- sprintf("same species as in %s", expert_label); absent <- sprintf("not in %s", expert_label)
    note("Compared with ", expert_label, ": ", sum(ec == same), " shared sequence(s) have the same",
         " species, ", sum(ec == absent), " are not in it, ", sum(!ec %in% c(same, absent)),
         " changed; expert choice used for ", sum(shared$source == "experts"), ".")
  }
  note("Shared sequences resolved by: ", paste(names(table(shared$source)), table(shared$source),
                                               sep = " = ", collapse = ", "), ".")
  if (any(!shared$include)) {
    note(sum(!shared$include), " shared sequence(s) left out of the FASTA (all rows dropped,",
         " or incomplete lineage).")
  }
}


# 7. CONSISTENCY CHECKS #######################################################

final <- derep %>% filter(include)

tree_issues <- check_tree(final, RANKS)
if (nrow(tree_issues) > 0) {
  write.csv2(tree_issues, out("report_taxa_with_several_parents.csv"), row.names = FALSE)
  note(n_distinct(tree_issues$taxon), " taxa have more than one parent lineage",
       " (report_taxa_with_several_parents.csv).")
}

stopifnot(!anyDuplicated(final$seq_trim),
          !DROP_IUPAC || all(str_detect(final$seq_trim, "^[ACGT]+$")))


# 8. EXPORT ###################################################################

fa_ext <- if (COMPRESS_FASTA) ".fa.gz" else ".fa"
f_tax <- out(paste0(db_stem, "_tax_assign_dada2", fa_ext))
dna <- DNAStringSet(final$seq_trim)
names(dna) <- tax_string(final, RANKS)
writeXStringSet(dna, f_tax, format = "fasta", compress = COMPRESS_FASTA, width = 20000)
message("Wrote ", length(dna), " records to ", f_tax)

## Correspondence table: every record -> its unique sequence and assigned name ####
# Same idea as the v9_correspondence.csv of the official v9 files.
lin_m <- as.matrix(derep[, RANKS])
assigned <- derep %>%
  transmute(seq_trim, ref_id, in_fasta = include, assigned_rank = resolved_to,
            assigned_name = lin_m[cbind(seq_len(n()), pmax(depth, 1))],
            resolution = why, across(all_of(RANKS))) %>%
  mutate(assigned_name = if_else(assigned_rank == "none", NA_character_, assigned_name))
correspondence <- seqs_ok %>%
  select(seq_id, region, species_original = Species, seq_trim) %>%
  left_join(assigned, by = "seq_trim") %>%
  arrange(ref_id, species_original, seq_id) %>%
  select(seq_id, ref_id, species_original, assigned_name, assigned_rank, in_fasta,
         resolution, all_of(RANKS), region, sequence = seq_trim)
f_corr <- out(paste0("correspondence_", db_stem, ".csv"))
write.csv2(correspondence, f_corr, row.names = FALSE, na = "")


# 9. OPTIONAL DADA2 SELF-CHECK ################################################
# Assigns a random subset of the reference sequences back against the new
# file. NOT an accuracy estimate (the queries are in the reference); it
# checks that DADA2 parses the file and returns the expected ranks.

if (RUN_DADA2_CHECK && requireNamespace("dada2", quietly = TRUE)) {
  set.seed(1)
  q <- final[str_detect(final$seq_trim, "^[ACGT]+$"), ]
  q <- q[sample(nrow(q), min(300, nrow(q))), ]
  tt <- dada2::assignTaxonomy(q$seq_trim, f_tax, taxLevels = RANKS,
                              minBoot = 50, multithread = TRUE)
  message(sprintf("DADA2 self-check on %d sequences: genus agreement %.1f%%, species agreement %.1f%%",
                  nrow(q), 100 * mean(tt[, "Genus"] == q$Genus, na.rm = TRUE),
                  100 * mean(tt[, "Species"] == q$Species, na.rm = TRUE)))
}


# SUMMARY #####################################################################

writeLines(c(paste("Database:", basename(dbfile)),
             paste("Run:", format(Sys.time())),
             paste("Backbone:", BACKBONE),
             paste0("taxLevels for assignTaxonomy(): c(\"", paste(RANKS, collapse = "\", \""), "\")"),
             sprintf("Fragment columns: %d-%d", bounds$start, bounds$end),
             sprintf("Aligned rbcL sequences: %d; kept after filtering: %d",
                     nrow(seqs_trimmed), nrow(seqs_ok)),
             sprintf("Unique sequences: %d (shared by >1 species: %d)",
                     nrow(derep), length(amb_seqs)),
             sprintf("Conflicts: CONFLICT_MODE = %s; UNNAMED_YIELD = %s; curation file: %s; expert file: %s",
                     CONFLICT_MODE, UNNAMED_YIELD,
                     if (is.null(CURATION_FILE)) "none" else CURATION_FILE,
                     if (nrow(expert) == 0) "none" else EXPERT_FILE),
             sprintf("Taxonomy FASTA records: %d", nrow(final)),
             "", "Notes:", paste("-", issues)),
           out("README_run_summary.txt"))
message("\nDone. See ", out("README_run_summary.txt"))
