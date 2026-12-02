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
#      taxo_Kociolek from v16.3).
#   2. Aligns species names that differ from the taxonomy sheets only by
#      case (logged).
#   3. Locates the 263 bp fragment (Diat_rbcL_708F / R3 primers removed) in
#      the alignment column. It masks the primers in the "Rbcl-263bp"
#      sequences and takes the most common start/end column pair.
#   4. Cuts that window from every aligned rbcL sequence and filters:
#      always no terminal gaps (fragment fully covered) and no internal
#      gaps; by default also no IUPAC ambiguity codes (DROP_IUPAC) and no
#      homopolymer > 8 nt (MAX_HOMOPOLYMER) (as in the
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
#   7. Writes, into a folder named after the release (e.g. diatbarcode_dada2_v16.3):
#        <db>_tax_assign_dada2.fa                   -> dada2::assignTaxonomy()
#        report_sequence_species_conflicts_<v>.xlsx -> snapshot of the conflicts
#        report_issues_<v>.xlsx                     -> all other reports, one
#                                                      sheet each, with an overview
#        README_run_summary_<v>.txt                 -> counts, taxLevels, notes
#      and updates your curation file (CURATION_FILE).
#
# CURATION WORKFLOW
#   1. Run the script. It creates CURATION_FILE (curation_conflicts.xlsx).
#   2. Open it and read its START_HERE sheet. Each group is one shared
#      sequence; "why" says in one sentence how it was resolved. Where you
#      disagree, write keep or drop in the yellow "decision" column. Save
#      and close the file.
#   3. Run the script again. It reads the input and, if anything changed,
#      rewrites CURATION_FILE: decisions and comments are kept, all other
#      columns are updated, new groups of a new release are added, and the
#      old version is saved in curation_backups/ with a time stamp. Only the
#      decision and comment cells are editable (sheet protection, no
#      password). Input is matched by sequence + species name, so it carries
#      over to new releases. The script never writes to the Diat.barcode
#      xlsx (dbfile).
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

## Expert file (optional): expert choices from an earlier release ####
## A correspondence file like
## v9_correspondence.csv from the INRAE "pipelines for metabarcoding" page.
## It needs the columns `sequence` (263 bp), `species_compromise` (the name
## the experts chose for that sequence) and the original names in a column
## `species_v<release>` (e.g. `species_v9`); that release ("v9") labels it
## in the reports.
## A choice is used only for a sequence that was already shared by several
## species in that release (so the experts really chose), and only if the
## chosen name is still among the species. NULL or a missing file = none.
EXPERT_FILE <- "v9_correspondence.csv"

## Output folder (created if missing). Reports and FASTA files go here. ####
## NULL = "diatbarcode_dada2_<release>", e.g. diatbarcode_dada2_v16.3
outdir <- NULL

## Taxonomic backbone ####
##  "auto"     : taxo_Kociolek if the sheet exists (v16.3+), otherwise taxo_RCM
##  "Kociolek" : taxo_Kociolek up to phylum, taxo_RCM above
##               -> Kingdom;Subkingdom;Phylum;Class;Order;Family;Genus;Species
##  "RCM"      : taxo_RCM only; same 8 ranks; reproduces the official
##               v15.2 DADA2 FASTA layout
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

## Curation file (xlsx). Created on the first run. At every later run the
## script reads its input and, if anything changed, rewrites it (keeping
## decisions and comments; the old version goes to curation_backups/).
## NULL = no curation file.
CURATION_FILE <- "curation_conflicts.xlsx"

## Compress FASTA output (.fa.gz, which DADA2 reads directly) ####
COMPRESS_FASTA <- FALSE

## Run a quick DADA2 self-assignment check at the end (needs dada2) ####
RUN_DADA2_CHECK <- TRUE


# Constants ####
# Ranks from lowest to highest, used to walk up and to order the lineage.
RANK_ORDER <- c("species", "genus", "family", "order", "subclass", "class",
                "subphylum", "phylum", "subkingdom", "kingdom", "empire")

db_stem <- gsub(" ", "_", tools::file_path_sans_ext(basename(dbfile)))
# Release label from the file name ("...release-version 16.3.xlsx" -> "v16.3")
db_version <- str_match(basename(dbfile), "(?i)version[ _-]*([0-9]+(\\.[0-9]+)*)")[, 2]
db_version <- if (is.na(db_version)) db_stem else paste0("v", db_version)
if (is.null(outdir)) outdir <- paste0("diatbarcode_dada2_", db_version)
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
out <- function(x) file.path(outdir, x)
issues <- character()  # summary of things to look at
note <- function(...) {
  msg <- paste0(...)
  issues <<- c(issues, msg)
  message("NOTE: ", msg)
}


# FUNCTIONS ###################################################################

# Reports are collected here and written to report_issues_<version>.xlsx at the end.
reports <- list()
add_report <- function(sheet, data, about) {
  reports[[sheet]] <<- list(data = as.data.frame(data), about = about)
}

write_reports <- function(path) {
  wb <- createWorkbook()
  hdr <- createStyle(textDecoration = "bold", fgFill = "#D9D9D9", border = "bottom",
                     wrapText = TRUE, valign = "top")
  ov <- data.frame(sheet = names(reports),
                   rows = vapply(reports, function(r) nrow(r$data), integer(1)),
                   about = vapply(reports, `[[`, character(1), "about"))
  addWorksheet(wb, "overview")
  writeData(wb, "overview", c(paste("Database:", basename(dbfile)),
                              "One sheet per report. 0 rows = nothing found."), colNames = FALSE)
  writeData(wb, "overview", ov, startRow = 4, headerStyle = hdr)
  setColWidths(wb, "overview", cols = 1:3, widths = c(26, 7, 110))
  for (sh in names(reports)) {
    d <- reports[[sh]]$data
    if (nrow(d) == 0) next
    addWorksheet(wb, sh)
    writeData(wb, sh, d, headerStyle = hdr, keepNA = FALSE)
    freezePane(wb, sh, firstActiveRow = 2)
    addFilter(wb, sh, rows = 1, cols = seq_along(d))
    w <- pmin(pmax(nchar(names(d)), vapply(d, function(x) max(c(0, nchar(as.character(x))), na.rm = TRUE), numeric(1))) + 2, 45)
    setColWidths(wb, sh, cols = seq_along(d), widths = w)
  }
  saveWorkbook(wb, path, overwrite = TRUE)
}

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
find_amplicon_bounds <- function(seqs, expected_length = 263) {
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

  preferred <- summ %>% filter(length == expected_length)
  if (nrow(preferred) == 0) {
    warning("No boundary pair of the expected length (", expected_length,
            " bp). Using the most frequent pair; check sheet fragment_bounds of report_issues_*.xlsx",
            call. = FALSE)
    chosen <- summ[1, ]
  } else {
    if (nrow(preferred) > 1) {
      warning("Several boundary pairs of the expected length. Using the most",
              " frequent; check sheet fragment_bounds of report_issues_*.xlsx", call. = FALSE)
    }
    chosen <- preferred[1, ]
  }
  list(start = chosen$start, end = chosen$end,
       length = chosen$length, count = chosen$count, table = summ)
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

# TRUE if release a ("v16.3") is later than release b ("v15.2")
rel_after <- function(a, b) {
  if (is.na(a) || is.na(b)) return(FALSE)
  pa <- numeric_version(sub("^v", "", a), strict = FALSE)
  pb <- numeric_version(sub("^v", "", b), strict = FALSE)
  if (is.na(pa) || is.na(pb)) return(!identical(a, b))
  pa > pb
}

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
    role[dec %in% "drop"] <- "dropped (curation file)"
    cand <- !(dec %in% "drop")
    if (any(dec %in% "keep")) {
      role[cand & !(dec %in% "keep")] <- "not kept (curation file)"
      cand <- dec %in% "keep"
      role[cand] <- "kept (curation file)"
      why <- if (sum(cand) == 1) sprintf("Curation file: kept %s", d$Species[cand])
             else sprintf("Curation file: kept %s, so their common rank", fmt_list(d$Species[cand]))
      r <- list(rows = cand, why = why)
    } else if (!any(cand)) {
      r <- list(rows = cand, why = "Curation file: every record dropped, so the sequence is left out")
    } else {
      r <- auto(cand, sprintf("Curation file: dropped %s; then automatic: ", fmt_list(d$Species[!cand])))
    }
    # rows new, or with other record counts, since the decision (e.g. a new release)
    last <- latest_rel(d$decided_in)
    sd <- since_decision(d)
    if (any(sd$added)) {
      role[sd$added] <- sprintf("%s; new since the decision (%s)", role[sd$added], last)
      r$why <- sprintf("%s; added since the decision (%s): %s", r$why, last,
                       fmt_list(d$Species[sd$added]))
    }
    if (any(sd$changed)) {
      ch <- sd$changed
      role[ch] <- sprintf("%s; records changed since the decision (%d -> %d)",
                          role[ch], d$n_seq_at_decision[ch], d$n_seq[ch])
      r$why <- sprintf("%s; records changed since the decision (%s): %s", r$why, last,
                       fmt_list(sprintf("%s %d->%d", d$Species[ch], d$n_seq_at_decision[ch], d$n_seq[ch])))
    }
    source <- "curation file"
  } else if (any(!is.na(d$exp_choice))) {
    # b. expert choice of an earlier release
    hit <- norm_name(d$Species) == norm_name(d$exp_choice)
    if (sum(hit) > 1) {  # e.g. "X" and "X cf." both match: prefer the exact name
      exact <- hit & key_name(d$Species) == key_name(d$exp_choice)
      hit <- if (any(exact)) exact else seq_len(n) == which(hit)[which.max(d$n_seq[hit])]
    }
    L <- expert_label
    exp_sp <- d$Species[hit][1]
    # If the records changed since that release and the automatic rule now
    # gives another single species, suggest that one and flag both rows.
    alt <- NULL
    if (d$exp_cat[1] %in% c("counts", "changed")) {
      d2 <- d; d2$exp_choice <- NA_character_
      a <- resolve_group(d2)
      if (sum(a$rows) == 1 && !any(a$rows & hit)) alt <- a
    }
    if (is.null(alt)) {
      new_sp <- d$n_seq_exp %in% 0
      role[hit] <- sprintf("chosen by experts (%s)", L)
      role[!hit & !new_sp] <- sprintf("not chosen by experts (%s)", L)
      role[!hit & new_sp] <- sprintf("not in %s (new; experts did not see it)", L)
      r <- list(rows = hit, why = sprintf("Experts chose %s (%s)", d$exp_choice[1], L))
      source <- "experts"
    } else {
      win <- alt$rows
      role <- alt$role
      role[win] <- sprintf("most records now (%d); experts (%s) chose %s",
                           d$n_seq[win], L, exp_sp)
      role[hit] <- if (d$n_seq_exp[hit] == d$n_seq[hit]) {
        sprintf("chosen by experts (%s); other species' records changed", L)
      } else {
        sprintf("chosen by experts (%s), but its records changed (%d -> %d)",
                L, d$n_seq_exp[hit], d$n_seq[hit])
      }
      r <- list(rows = win, why = sprintf(paste0(
        "Records changed since %s: %s now has the most records (%d of %d); ",
        "experts had chosen %s"),
        L, d$Species[win], d$n_seq[win], sum(d$n_seq), exp_sp))
      source <- "experts overruled"
    }
  } else {
    r <- auto(rep(TRUE, n), sprintf("Automatic (%s): ", CONFLICT_MODE))
    source <- "auto"
  }
  lin <- if (any(r$rows)) lin_of(r$rows) else setNames(rep(NA_character_, length(RANKS)), RANKS)
  include <- any(r$rows) && all(d$complete[r$rows])
  list(lineage = lin, include = include, role = role, source = source,
       why = r$why, result = result_label(lin, include), rows = r$rows)
}

# Expert correspondence file: species of each 263 bp sequence in that
# release, and the experts' choice.
read_expert <- function(path) {
  empty <- tibble(seq_trim = character(), exp_n = list(), exp_choice = character())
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
    summarise(exp_n = list(table(sp)), exp_choice = dplyr::first(choice), .groups = "drop")
}

# Compare a shared sequence now and in the expert file (whole group).
# `now_n` and `old_n` are record counts named by species (old_n NULL if the
# sequence is not in the file). Returns a category and one sentence.
compare_expert <- function(now_n, old_n) {
  L <- expert_label
  if (is.null(old_n)) return(c("absent", sprintf("sequence not in %s", L)))
  old_n <- setNames(as.integer(old_n), names(old_n))
  added <- names(now_n)[!key_name(names(now_n)) %in% key_name(names(old_n))]
  gone  <- names(old_n)[!key_name(names(old_n)) %in% key_name(names(now_n))]
  common <- names(now_n)[key_name(names(now_n)) %in% key_name(names(old_n))]
  before <- old_n[match(key_name(common), key_name(names(old_n)))]
  changed <- common[now_n[common] != before]
  counts <- if (length(changed)) paste0("records changed: ", fmt_list(sprintf("%s %d->%d", changed,
             before[match(changed, common)], now_n[changed]))) else NULL
  if (length(old_n) == 1) {
    return(c("single", paste(c(sprintf("%s had only %s (%d)", L, names(old_n), old_n),
                               if (length(added)) sprintf("added since: %s", fmt_list(added))), collapse = "; ")))
  }
  if (!length(added) && !length(gone)) {
    if (is.null(counts)) return(c("same", sprintf("same species and records as in %s", L)))
    return(c("counts", sprintf("same species as in %s; %s", L, counts)))
  }
  c("changed", paste(c(if (length(added)) sprintf("added since %s: %s", L, fmt_list(added)),
                       if (length(gone)) sprintf("%s also had: %s", L, fmt_list(gone)),
                       counts), collapse = "; "))
}

# Read the user's curation sheet. Returns one row per (sequence, species).
read_curation <- function(path) {
  empty <- tibble(seq_trim = character(), Species = character(),
                  decision = character(), comment = character(), decided_in = character(),
                  first_seen = character(), n_seq_at_decision = character(),
                  decision_as_written = character(), comment_as_written = character())
  if (is.null(path) || !file.exists(path)) return(empty)
  # column names are on row 2 below the banner (row 1 in older files)
  first <- read_excel(path, sheet = "conflicts", col_names = FALSE, n_max = 1,
                      col_types = "text", .name_repair = "minimal")
  x <- read_excel(path, sheet = "conflicts", col_types = "text",
                  skip = if ("sequence" %in% unlist(first)) 0 else 1)
  # input that matched nothing in an earlier run is kept in sheet unused_input
  if ("unused_input" %in% excel_sheets(path)) {
    x <- bind_rows(x, read_excel(path, sheet = "unused_input", col_types = "text"))
  }
  if (!all(c("sequence", "Species") %in% names(x))) {
    stop(path, ": sheet 'conflicts' needs the columns 'sequence' and 'Species'.")
  }
  if ("group_mode" %in% names(x) && any(!is.na(x$group_mode))) {
    note("Curation sheet: the column 'group_mode' is no longer used and was ignored.")
  }
  for (cl in c("decision", "comment", "decided_in", "first_seen", "n_seq_at_decision",
               "decision_as_written", "comment_as_written")) {
    if (!cl %in% names(x)) x[[cl]] <- NA_character_
  }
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
              comment, decided_in, first_seen, n_seq_at_decision,
              decision_as_written = na_if(tolower(str_squish(decision_as_written)), ""),
              comment_as_written) %>%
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

# Write the conflict workbook. kind = "curation" (CURATION_FILE, the
# curator's working copy, read by the script) or "snapshot" (copy in the
# output folder, not read by the script).
GROUP_COLS <- c("group", "review", "result", "why", "expert_comparison", "conflict_rank", "sequence")

# Rows of a decided group that are new, or whose record count changed,
# since the group's decision or comment was last changed
since_decision <- function(d) {
  decided <- any(!is.na(d$decision))
  list(added   = decided & is.na(d$decision) & is.na(d$n_seq_at_decision),
       changed = decided & !is.na(d$n_seq_at_decision) & d$n_seq != d$n_seq_at_decision)
}

# Where a group stands for the curator, from first_seen / decision / decided_in
latest_rel <- function(x) {
  x <- unique(na.omit(x))
  if (!length(x)) NA_character_ else Reduce(function(a, b) if (rel_after(b, a)) b else a, x)
}
earliest_rel <- function(x) {
  x <- unique(na.omit(x))
  if (!length(x)) NA_character_ else Reduce(function(a, b) if (rel_after(a, b)) b else a, x)
}
review_status <- function(d) {
  if (any(!is.na(d$decision))) {
    last <- latest_rel(d$decided_in)
    sd <- since_decision(d)
    if (any(sd$added)) return(sprintf("species added after the decision (%s): review", last))
    if (any(sd$changed)) return(sprintf("records changed after the decision (%s): review", last))
    return(sprintf("decided (%s)", last))
  }
  cur <- d$first_seen %in% db_version
  if (all(cur)) return(sprintf("new in %s", db_version))
  if (any(cur)) return(sprintf("species added in %s", db_version))
  sprintf("unchanged since %s", earliest_rel(d$first_seen))
}

# Fingerprint of what a curation file shows (everything but the date), so
# that an unchanged file is not rewritten. Stored in the hidden sheet "lists".
content_hash <- function(rep, unused) {
  f <- tempfile()
  saveRDS(list(as.data.frame(rep), as.data.frame(unused), basename(dbfile),
               if (nrow(expert) > 0) basename(EXPERT_FILE) else ""), f)
  h <- unname(tools::md5sum(f)); unlink(f); h
}

# Table for the "columns" sheet: column, scope, meaning (one value per line)
column_guide <- function(rep) {
  L <- expert_label; has_expert <- nrow(expert) > 0
  ln <- function(...) paste(c(...), collapse = "\n")
  rows <- list(
    c("group", "whole group",
      "Number of the group (one shared sequence). The worst conflicts (highest conflict_rank) come first."),
    c("review", "whole group", ln(
      "Where the group stands (filled in by the script). Start here: filter on it.",
      sprintf("new in %s                - the group is new in the curation file", db_version),
      sprintf("species added in %s      - an undecided group gained species", db_version),
      "species added after the decision (v...): review  - a decided group gained species that the",
      "                                decision did not consider",
      "records changed after the decision (v...): review - in a decided group, record counts changed",
      "                                (see n_seq_at_decision)",
      "decided (v...)                - decided in that release, nothing added since",
      "unchanged since v...          - undecided, no change since that release")),
    c("decision", "per row", ln(
      "INPUT (yellow). Empty = no decision: the group is resolved by the expert file or the",
      "        automatic rule ('why' says which).",
      "keep  - this species is right. Only rows marked keep are used: one keep = that species,",
      "        several = the lowest rank they share.",
      "drop  - this record is wrong for this sequence (e.g. misidentified). The other rows are",
      "        resolved automatically. Dropping every row leaves the sequence out of the FASTA.")),
    c("comment", "per row", "INPUT (yellow). Free text, kept from run to run."),
    c("decided_in", "per row", ln(
      "Release in which this row's decision was entered or last changed (filled in by the script).",
      "Decisions carry over to later releases; this shows where they come from.")),
    c("Species", "per row", "Species name as in the Diat.barcode xlsx (input is matched by sequence + Species)."),
    c("n_seq", "per row", "Number of records of this species with this sequence."),
    if (has_expert) c(paste0("n_seq_", L), "per row", ln(
      sprintf("Number of records of this species with this sequence in %s.", L),
      sprintf("0 = species not there; empty = sequence not in %s.", L))),
    c("first_seen", "per row",
      "Release in which this row first appeared in the curation file (filled in by the script)."),
    c("n_seq_at_decision", "per row", ln(
      "In a decided group: n_seq when a decision or comment of the group was last changed (filled in",
      "by the script). Rows added since then, or whose n_seq differs, are marked in 'role', 'why' and",
      "'review'. To confirm the group as it is now, change a decision or write a comment in it.")),
    c("role", "per row", ln(
      "What happened to this row.",
      "Curation file:  kept (curation file) | dropped (curation file) | not kept (curation file)",
      "                + '; new since the decision (v...)' or '; records changed since the decision (a -> b)'",
      if (has_expert) c(
        sprintf("Expert file:    chosen by experts (%s) | not chosen by experts (%s) |", L, L),
        sprintf("                not in %s (new; experts did not see it)", L),
        sprintf("Records changed since %s:  most records now (n); experts (%s) chose X |", L, L),
        sprintf("                chosen by experts (%s), but its records changed (a -> b) |", L),
        sprintf("                chosen by experts (%s); other species' records changed", L)),
      "Automatic:      most records | fewer records | tie for most records |",
      "                yields to named congener | used")),
    c("result", "whole group", ln(
      "Name that goes into the FASTA, with its rank, e.g. 'Navicula (Genus)'.",
      "'not in FASTA' = the sequence is left out.")),
    c("why", "whole group", ln(
      "Which rule decided, in one sentence:",
      "Curation file: ...   (decision column)",
      if (has_expert) c(sprintf("Experts chose X (%s)   (expert file)", L),
                        sprintf("Records changed since %s: ...   (expert file, overruled by changed record counts)", L)),
      sprintf("Automatic (%s): ...", CONFLICT_MODE))),
    if (has_expert) c("expert_comparison", "whole group", ln(
      sprintf("This sequence now vs in %s:", L),
      sprintf("same species and records as in %s", L),
      sprintf("same species as in %s; records changed: A 1->5", L),
      sprintf("added since %s: ...  /  %s also had: ...", L, L),
      sprintf("%s had only X (n)", L),
      sprintf("sequence not in %s", L))),
    c("conflict_rank", "whole group", "Highest rank at which the species of the group disagree (Phylum = worst)."),
    c("Genus ... Kingdom", "per row", "Lineage of this species in the taxonomic backbone."),
    c("seq_ids", "per row", "Sequence IDs of the records of this species with this sequence."),
    c("sequence", "whole group", "The shared 263 bp sequence."))
  rows <- rows[!vapply(rows, is.null, logical(1))]
  setNames(as.data.frame(do.call(rbind, rows)), c("column", "describes", "meaning and values"))
}

write_curation_sheet <- function(rep, unused, path, kind = c("curation", "snapshot")) {
  kind <- match.arg(kind)
  has_expert <- nrow(expert) > 0
  L <- expert_label
  cur_name <- if (is.null(CURATION_FILE)) "the curation file" else basename(CURATION_FILE)
  wb <- createWorkbook()
  addWorksheet(wb, "START_HERE")
  addWorksheet(wb, "conflicts")
  addWorksheet(wb, "columns")
  if (nrow(unused) > 0) addWorksheet(wb, "unused_input")
  addWorksheet(wb, "lists", visible = FALSE)
  writeData(wb, "lists", c("keep", "drop"), startCol = 1, colNames = FALSE)
  writeData(wb, "lists", content_hash(rep, unused), startCol = 2, colNames = FALSE)

  # --- conflicts: row 1 = banner (whole group / per row), row 2 = headers
  n <- nrow(rep); rows <- seq_len(n) + 2
  hdr <- createStyle(textDecoration = "bold", fgFill = "#D9D9D9", border = "bottom",
                     wrapText = TRUE, valign = "top")
  writeData(wb, "conflicts", rep, startRow = 2, headerStyle = hdr, keepNA = FALSE)
  scope <- ifelse(names(rep) %in% GROUP_COLS, "group", "row")
  runs <- rle(scope); ends <- cumsum(runs$lengths); starts <- ends - runs$lengths + 1
  for (k in seq_along(starts)) {
    cols <- starts[k]:ends[k]; g <- runs$values[k] == "group"
    label <- if (g) { if (length(cols) > 2) "WHOLE GROUP (same on all its rows)" else "GROUP" }
             else   { if (length(cols) > 2) "PER ROW (this species)" else "PER ROW" }
    writeData(wb, "conflicts", label, startRow = 1, startCol = starts[k])
    if (length(cols) > 1) mergeCells(wb, "conflicts", rows = 1, cols = cols)
    addStyle(wb, "conflicts", createStyle(textDecoration = "bold", border = "TopBottomLeftRight",
                                           fgFill = if (g) "#9DC3E6" else "#A9D08E"),
             rows = 1, cols = cols, gridExpand = TRUE)
  }
  in_cols <- match(c("decision", "comment"), names(rep))
  odd <- rows[rep$group %% 2 == 1]
  if (length(odd) > 0) {
    addStyle(wb, "conflicts", createStyle(fgFill = "#EAF1FB"), rows = odd,
             cols = seq_along(rep), gridExpand = TRUE)
  }
  addStyle(wb, "conflicts", createStyle(textDecoration = "bold"), rows = rows,
           cols = match("result", names(rep)), stack = TRUE)
  # input cells: yellow, and (in the curation file) the only unlocked cells
  addStyle(wb, "conflicts", createStyle(fgFill = "#FFF2CC", border = "TopBottomLeftRight",
                                         borderColour = "#BF9000", locked = kind == "snapshot"),
           rows = rows, cols = in_cols, gridExpand = TRUE)
  addStyle(wb, "conflicts", createStyle(fgFill = "#FFD966", textDecoration = "bold",
                                         border = "bottom", wrapText = TRUE, valign = "top"),
           rows = 2, cols = in_cols)
  if (n > 0) suppressWarnings({  # openxlsx 4.2.5 warns spuriously here
    dataValidation(wb, "conflicts", cols = in_cols[1], rows = rows, type = "list",
                   value = "'lists'!$A$1:$A$2")
  })
  freezePane(wb, "conflicts", firstActiveRow = 3, firstActiveCol = match("Species", names(rep)) + 1)
  addFilter(wb, "conflicts", rows = 2, cols = seq_along(rep))
  widths <- c(group = 7, review = 26, decision = 10, comment = 22, Species = 32, n_seq = 7, role = 34,
              result = 30, why = 50, expert_comparison = 45, conflict_rank = 11,
              seq_ids = 22, sequence = 30)
  widths[paste0("n_seq_", L)] <- 9
  widths[c("decided_in", "first_seen", "n_seq_at_decision")] <- 10
  setColWidths(wb, "conflicts", cols = seq_along(rep),
               widths = ifelse(names(rep) %in% names(widths), widths[names(rep)], 16))
  # decision_as_written: the decision as this script last wrote it, to see
  # when it is changed (hidden, not for editing)
  setColWidths(wb, "conflicts", cols = match(c("decision_as_written", "comment_as_written"), names(rep)),
               widths = 8, hidden = TRUE)
  # Lock everything but decision/comment (no password: Review > Unprotect
  # sheet lifts it). Filtering and column widths stay allowed.
  protectWorksheet(wb, "conflicts", lockAutoFilter = FALSE, lockFormattingColumns = FALSE,
                   lockFormattingRows = FALSE, lockSelectingLockedCells = FALSE,
                   lockSelectingUnlockedCells = FALSE)

  # --- columns: the column guide
  cg <- column_guide(rep)
  writeData(wb, "columns", cg, headerStyle = hdr)
  setColWidths(wb, "columns", cols = 1:3, widths = c(18, 13, 100))
  addStyle(wb, "columns", createStyle(wrapText = TRUE, valign = "top"),
           rows = seq_len(nrow(cg)) + 1, cols = 1:3, gridExpand = TRUE)
  addStyle(wb, "columns", createStyle(fgFill = "#FFF2CC", wrapText = TRUE, valign = "top"),
           rows = which(cg$column %in% c("decision", "comment")) + 1, cols = 1:3, gridExpand = TRUE)
  addStyle(wb, "columns", createStyle(textDecoration = "bold", valign = "top"),
           rows = seq_len(nrow(cg)) + 1, cols = 1, stack = TRUE)

  # --- START_HERE
  head_txt <- if (kind == "curation") c(
    sprintf("CURATION FILE (%s). Input goes into the yellow columns of sheet 'conflicts'; the rest is locked.", cur_name),
    "Close this file before running the script. The script reads the input, and if anything changed it",
    "rewrites this file (keeping 'decision' and 'comment') after saving the old version in 'curation_backups'.")
  else c(
    sprintf("SNAPSHOT of the conflicts in %s. The script does not read this file.", db_version),
    sprintf("Input goes into %s (next to the script). This file is for reading or sending to others.", cur_name))
  txt <- c(
    head_txt,
    sprintf("Diat.barcode file: %s.  Expert file: %s.  Written: %s.", basename(dbfile),
            if (has_expert) sprintf("%s (%s)", basename(EXPERT_FILE), L) else "none",
            format(Sys.time(), "%Y-%m-%d %H:%M")),
    "",
    "WHAT THIS IS",
    "Each GROUP is one 263 bp sequence that occurs in records of several species. Each ROW is one",
    "of those species. The FASTA can only give one name per sequence, so each group is resolved.",
    "The worst conflicts (different families, orders, ...) come first. The banner above the column",
    "names shows which columns describe the whole group and which ones the single row (species).",
    "Sheet 'columns' explains every column and its values.",
    "",
    "WHAT TO DO",
    "1. Start with column 'review' (filter on it): it says which groups are new, which gained species,",
    "   and which decided groups changed after the decision ('... : review'); those need a look",
    "   even though they already have a decision. Then go through the groups in sheet 'conflicts'.",
    "   For each group read 'result' (the name that goes into the FASTA) and 'why' (how it was decided).",
    "2. If you agree: leave 'decision' empty.",
    "3. If you disagree: write keep or drop in the yellow 'decision' column of the rows:",
    "     keep - this species is right. Only rows marked keep are used. One keep = that species;",
    "            several keeps = the lowest rank they share (two Navicula species give Navicula).",
    "     drop - this record is wrong for this sequence (e.g. misidentified). The remaining rows",
    "            are resolved automatically (rule 3 below; the expert choice is then not used).",
    "            Dropping every row leaves the sequence out of the FASTA.",
    "   'comment' is free text for notes.",
    sprintf("4. Save and close %s, and run the script again.", cur_name),
    "5. Look at the updated file: 'result', 'why' and 'role' show the effect of the input.",
    "   Input that matches nothing any more is kept in sheet 'unused_input'.",
    "",
    "Input is matched by sequence + species name, so it also works for later releases. Rows can be",
    "filtered (not sorted, because the sheet is locked).",
    "",
    "HOW A GROUP IS DECIDED (first rule that applies)",
    "  1. The curation file: 'decision'. Decisions carry over to later releases ('decided_in' shows",
    "     where they come from). If a decided group gains species or its record counts change, 'review'",
    "     says so; to confirm the group as it is now, change a decision or write a comment in it",
    "     (e.g. 'checked v16.3').",
    if (has_expert) c(
      sprintf("  2. The expert choice of %s (EXPERT_FILE), if %s already had this sequence in several", L, L),
      "     species and the chosen name is still one of them. Exception: if the records changed since",
      sprintf("     %s and rule 3 now gives another single species, that species is used instead; 'role'", L),
      "     and 'why' say so.")
    else "  2. (no expert file was given)",
    "  3. Automatic: sp./cf./aff. records yield to a named species of the same genus; then the",
    "     species with the most records wins (CONFLICT_MODE 'top'; a tie gives the rank the tied",
    "     species share) or the rank all species share (CONFLICT_MODE 'lca').")
  writeData(wb, "START_HERE", txt, colNames = FALSE)
  setColWidths(wb, "START_HERE", cols = 1, widths = 110)
  addStyle(wb, "START_HERE", createStyle(textDecoration = "bold", fontSize = 12,
                                         fontColour = if (kind == "curation") "#375623" else "#C00000"),
           rows = seq_along(head_txt), cols = 1)
  addStyle(wb, "START_HERE", createStyle(textDecoration = "bold"),
           rows = which(txt %in% c("WHAT THIS IS", "WHAT TO DO",
                                   "HOW A GROUP IS DECIDED (first rule that applies)")), cols = 1)
  if (nrow(unused) > 0) writeData(wb, "unused_input", unused, headerStyle = hdr)
  saveWorkbook(wb, path, overwrite = TRUE)
}

# Update CURATION_FILE in place, only if its content changed and it is not
# open; the old version goes to curation_backups/ with a time stamp.
update_curation_file <- function(rep, unused) {
  f <- CURATION_FILE
  locks <- file.path(dirname(f), c(paste0(".~lock.", basename(f), "#"), paste0("~$", basename(f))))
  if (any(file.exists(locks))) {
    note("CURATION_FILE ", f, " is open in a spreadsheet program, so it was NOT updated",
         " (its input was used). Close it and run the script again to update it.")
    return(invisible(FALSE))
  }
  existed <- file.exists(f)
  if (existed) {
    old_hash <- tryCatch(suppressMessages(read_excel(f, sheet = "lists", col_names = FALSE,
                                                     range = "B1:B1"))[[1]],
                         error = function(e) NA)
    if (identical(as.character(old_hash), content_hash(rep, unused))) {
      message("Curation file unchanged: ", f)
      return(invisible(TRUE))
    }
    bdir <- file.path(dirname(f), "curation_backups")
    dir.create(bdir, showWarnings = FALSE)
    backup <- file.path(bdir, paste0(tools::file_path_sans_ext(basename(f)), "_",
                                     format(file.mtime(f), "%Y-%m-%d_%H%M%S"), ".xlsx"))
    file.copy(f, backup, overwrite = TRUE)
  }
  ok <- tryCatch({ write_curation_sheet(rep, unused, f, "curation"); TRUE },
                 error = function(e) { note("Could not write CURATION_FILE ", f, ": ", conditionMessage(e)); FALSE })
  if (ok) note(if (existed) "Updated" else "Created", " the curation file ", f,
               if (existed) paste0(" (old version: ", backup, ").") else
                 ": write keep/drop in its yellow column where needed and run the script again.")
  invisible(ok)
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
taxo_Koc <- if ("taxo_Kociolek" %in% sheets_avail) read_taxo_sheet(dbfile, "taxo_Kociolek") else NULL

if (BACKBONE == "auto") BACKBONE <- if (!is.null(taxo_Koc)) "Kociolek" else "RCM"
if (BACKBONE == "Kociolek" && is.null(taxo_Koc)) stop("No taxo_Kociolek sheet in this release.")
if (!BACKBONE %in% c("Kociolek", "RCM")) stop("BACKBONE must be \"auto\", \"Kociolek\" or \"RCM\".")
message("Taxonomic backbone: ", BACKBONE)

seq_col <- find_alignment_column(seq_info)
message("Alignment column: ", seq_col)

seq_info <- seq_info %>%
  mutate(Species = clean_name(Species),
         `Amplified region` = clean_name(`Amplified region`))

## The same Sequence ID twice among rbcL records (e.g. under two species names)
dup_ids <- seq_info %>%
  filter(tolower(`Amplified region`) %in% RBCL_REGIONS) %>%
  transmute(seq_id = as.character(`Sequence ID`), region = `Amplified region`, Species,
            aligned = .data[[seq_col]]) %>%
  group_by(seq_id) %>%
  filter(n() > 1) %>%
  mutate(same_sequence_in_all_copies = n_distinct(aligned) == 1) %>%
  ungroup() %>%
  select(-aligned) %>%
  arrange(seq_id)
add_report("duplicate_sequence_ids", dup_ids,
           "Sequence IDs that occur more than once among rbcL records; each copy is used as a separate record.")
if (nrow(dup_ids) > 0) {
  note(n_distinct(dup_ids$seq_id), " Sequence ID(s) occur more than once among rbcL records",
       " (report_issues_*.xlsx: duplicate_sequence_ids): ", paste(unique(dup_ids$seq_id), collapse = ", "))
}

region_lc <- tolower(seq_info$`Amplified region`)
is_263  <- region_lc == REGION_263
is_rbcl <- region_lc %in% RBCL_REGIONS
message("Sequences by 'Amplified region' used: ",
        paste(names(table(seq_info$`Amplified region`[is_rbcl])),
              table(seq_info$`Amplified region`[is_rbcl]), sep = " = ", collapse = ", "))


# 2. SPECIES NAMES ###########################################################

## Species spelling: align with the taxonomy sheets where only case differs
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
  bounds <- find_amplicon_bounds(seqs_masked, EXPECTED_LENGTH)
  add_report("fragment_bounds", bounds$table,
             paste0("Start/end alignment columns of the 263 bp fragment in the Rbcl-263bp records",
                    " (primers masked); the most frequent pair of the expected length is used."))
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
    gaps_internal > 0                           ~ "internal gaps",
    DROP_IUPAC & iupac                          ~ "IUPAC ambiguity code",
    homopol > MAX_HOMOPOLYMER                   ~ "homopolymer",
    TRUE ~ NA_character_))

seqs_ok  <- seqs_trimmed %>% filter(is.na(fail_reason))
seqs_bad <- seqs_trimmed %>% filter(!is.na(fail_reason))

message("Filtering of ", nrow(seqs_trimmed), " aligned rbcL sequences:")
print(table(coalesce(seqs_trimmed$fail_reason, "kept")))

## Reports on what was lost ####
add_report("removed_sequences",
           seqs_bad %>% select(seq_id, region, Species, fail_reason, n_gaps,
                               pct_gaps, gap_at_start, gap_at_end, gaps_internal,
                               len, seq_aln),
           "rbcL records removed by the sequence filters, with the reason and the gap profile.")

species_dropped <- setdiff(unique(seqs_trimmed$Species), unique(seqs_ok$Species))
genus_dropped   <- setdiff(unique(seqs_trimmed$Genus_from_name), unique(seqs_ok$Genus_from_name))

add_report("dropped_species",
           seqs_bad %>% filter(Species %in% species_dropped) %>% arrange(Species) %>%
             select(Species, seq_id, fail_reason, n_gaps, gap_at_start, gap_at_end,
                    gaps_internal, seq_aln),
           "Species that lost all their records in the filters (so they are not in the FASTA).")

genus_retention <- seqs_trimmed %>%
  group_by(Genus = Genus_from_name) %>%
  summarise(n_seq_before     = n(),
            n_seq_after      = sum(is.na(fail_reason)),
            n_species_before = n_distinct(Species),
            n_species_after  = n_distinct(Species[is.na(fail_reason)]),
            .groups = "drop") %>%
  mutate(genus_fully_dropped = n_seq_after == 0)
add_report("genus_retention", genus_retention,
           "Records and species per genus before and after the filters.")

if (length(species_dropped) > 0) {
  note(length(species_dropped), " species and ", length(genus_dropped),
       " genera lost entirely in sequence filtering (report_issues_*.xlsx: dropped_species,",
       " genus_retention). Genera lost: ",
       paste(sort(genus_dropped), collapse = ", "))
}


# 5. LINEAGE OF EACH SPECIES ##################################################

# Kociolek: taxo_Kociolek, with taxo_RCM for taxa it lacks and above phylum
sheets <- if (BACKBONE == "Kociolek") list(Kociolek = taxo_Koc, RCM = taxo_RCM) else list(RCM = taxo_RCM)
OUT_RANKS <- c(Kingdom = "kingdom", Subkingdom = "subkingdom", Phylum = "phylum",
               Class = "class", Order = "order", Family = "family",
               Genus = "genus", Species = "species")
RANKS <- names(OUT_RANKS)

species_list <- sort(unique(seqs_ok$Species))
walks <- lapply(species_list, walk_lineage, start_rank = "species", sheets = sheets)

lineages <- map_dfr(walks, function(l) as_tibble(as.list(setNames(unname(l[OUT_RANKS]), RANKS))))
lineages$Species <- species_list

lineage_problems <- tibble(Species = rep(species_list, lengths(lapply(walks, attr, "problems"))),
                           problem = unlist(lapply(walks, attr, "problems")))

# Species not found at all: genus from the first word of the name, then retry
no_genus <- is.na(lineages$Genus)
if (any(no_genus)) {
  note(sum(no_genus), " species not in the taxonomy sheets; genus taken from the name: ",
       paste(lineages$Species[no_genus], collapse = ", "))
  for (i in which(no_genus)) {
    g <- word(lineages$Species[i], 1)
    l <- walk_lineage(g, "genus", sheets)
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
rep_df <- lineages %>% filter(!complete) %>% select(all_of(RANKS)) %>%
  mutate(problem = "incomplete lineage (left out of taxonomy FASTA)") %>%
  bind_rows(lineage_problems %>% left_join(lineages %>% select(all_of(RANKS)), by = "Species"))
add_report("linking_issues", rep_df,
           "Problems in the taxonomy sheets met while building lineages (several parents, unknown ranks, incomplete lineages).")
if (nrow(rep_df) > 0) {
  note(sum(!lineages$complete), " species with incomplete lineage (left out of the taxonomy",
       " FASTA); ", n_distinct(lineage_problems$problem),
       " distinct problem(s) while walking the backbone (report_issues_*.xlsx: linking_issues): ",
       paste(head(unique(lineage_problems$problem), 5), collapse = "; "))
}

# Species whose first word differs from the genus in the backbone: the
# FASTA header then has e.g. "...;Staurosira;Pseudostaurosira brevistriata;".
genus_mismatch <- lineages %>%
  filter(!is.na(Genus), word(Species, 1) != Genus) %>%
  select(Species, Genus_in_backbone = Genus)
add_report("genus_name_mismatch", genus_mismatch,
           "Species whose first word differs from their genus in the backbone.")
if (nrow(genus_mismatch) > 0) {
  note(nrow(genus_mismatch), " species name(s) whose genus differs from the backbone",
       " (report_issues_*.xlsx: genus_name_mismatch): ",
       paste0(head(genus_mismatch$Species, 10), " [", head(genus_mismatch$Genus_in_backbone, 10), "]",
              collapse = "; "))
}

# Names that differ only by case, spaces, "_" or "." are probably duplicates
near_dup <- tibble(Species = unique(seqs_ok$Species)) %>%
  mutate(key = gsub("[ _.]", "", tolower(Species))) %>%
  group_by(key) %>% filter(n() > 1) %>% ungroup()
add_report("near_duplicate_names", near_dup,
           "Species names that differ only by case, spaces, '_' or '.' (probably the same taxon).")
if (nrow(near_dup) > 0) {
  note("Possibly duplicated species names (report_issues_*.xlsx: near_duplicate_names): ",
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
  left_join(curation %>% select(seq_trim, Species, decision, comment, decided_in, first_seen,
                                n_seq_at_decision, decision_as_written, comment_as_written),
            by = c("seq_trim", "Species")) %>%
  # decided_in: release in which the decision was entered or last changed;
  # first_seen: release in which the row first appeared in the curation file;
  # n_seq_at_decision: record counts when the group's decisions or comments
  # were last changed (the reference for "records changed / species added
  # after the decision")
  mutate(dec_changed = is.na(decision) != is.na(decision_as_written) |
           (!is.na(decision) & decision != coalesce(decision_as_written, "")),
         com_changed = is.na(comment) != is.na(comment_as_written) |
           (!is.na(comment) & comment != coalesce(comment_as_written, "")),
         decided_in = case_when(is.na(decision) ~ NA_character_,
                                dec_changed ~ db_version,
                                TRUE ~ coalesce(decided_in, db_version)),
         first_seen = coalesce(first_seen, db_version),
         n_seq_at_decision = suppressWarnings(as.integer(n_seq_at_decision))) %>%
  group_by(seq_trim) %>%
  mutate(n_seq_at_decision = if (!any(!is.na(decision))) NA_integer_
                             else if (any(dec_changed | com_changed) || all(is.na(n_seq_at_decision))) n_seq
                             else n_seq_at_decision) %>%
  ungroup() %>%
  mutate(decision_as_written = decision, comment_as_written = comment) %>%
  select(-dec_changed, -com_changed)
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
  old_n <- d$exp_n[[1]]
  cmp <- compare_expert(setNames(d$n_seq, d$Species), old_n)
  d$exp_cat <- cmp[1]; d$expert_comparison <- cmp[2]
  d$n_seq_exp <- if (is.null(old_n)) NA_integer_ else
    coalesce(as.integer(old_n)[match(key_name(d$Species), key_name(names(old_n)))], 0L)
  # the expert choice counts only if that release had a conflict and the name is still there
  ok <- length(old_n) > 1 && any(norm_name(d$Species) == norm_name(d$exp_choice[1]), na.rm = TRUE)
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
    tibble(group = match(g, grp_order), review = review_status(d),
           decision = d$decision, comment = d$comment, decided_in = d$decided_in,
           Species = d$Species, n_seq = d$n_seq, n_seq_exp = d$n_seq_exp,
           first_seen = d$first_seen, n_seq_at_decision = d$n_seq_at_decision,
           role = r$role, result = r$result, why = r$why,
           expert_comparison = d$expert_comparison,
           conflict_rank = lca_rank[[g]]) %>%
      bind_cols(d[, rev(RANKS[-length(RANKS)])]) %>%
      mutate(seq_ids = d$seq_ids, sequence = d$seq_trim,
             decision_as_written = d$decision_as_written,
             comment_as_written = d$comment_as_written) %>%
      arrange(desc(n_seq))
  })
  if (nrow(expert) == 0) {
    conflict_report$expert_comparison <- NULL; conflict_report$n_seq_exp <- NULL
  } else {
    names(conflict_report)[names(conflict_report) == "n_seq_exp"] <- paste0("n_seq_", expert_label)
  }

  unused_input <- curation %>%
    filter(!is.na(decision) | !is.na(comment)) %>%
    anti_join(amb, by = c("seq_trim", "Species")) %>%
    select(sequence = seq_trim, Species, decision, comment, decided_in, first_seen,
           n_seq_at_decision, decision_as_written, comment_as_written)
  if (nrow(unused_input) > 0) {
    note(nrow(unused_input), " row(s) of curation input match no current conflict",
         " (kept in sheet 'unused_input' of the curation file).")
  }

  f_rep <- out(paste0("report_sequence_species_conflicts_", db_version, ".xlsx"))
  write_curation_sheet(conflict_report, unused_input, f_rep, "snapshot")
  if (!is.null(CURATION_FILE)) update_curation_file(conflict_report, unused_input)

  deep <- shared %>% filter(coalesce(match(lca_rank, RANKS), 0L) < match("Family", RANKS))
  note(length(amb_seqs), " sequences are shared by >1 species (see the curation file); ",
       nrow(deep), " of them across families or higher ranks (likely misidentified records): ",
       paste(head(deep$Species_all, 10), collapse = " || "))
  ec <- table(factor(map_chr(amb_split, ~ .x$exp_cat[1]),
                      levels = c("same", "counts", "changed", "single", "absent")))
  if (nrow(expert) > 0) {
    note("Compared with ", expert_label, ": ", ec[["same"]], " shared sequence(s) with the same species",
         " and records, ", ec[["counts"]], " with the same species but other record counts, ",
         ec[["changed"]], " with species added or gone, ", ec[["single"]], " with only one species in ",
         expert_label, ", ", ec[["absent"]], " not in it; expert choice used for ",
         sum(shared$source == "experts"), ", overruled by changed record counts for ",
         sum(shared$source == "experts overruled"), ".")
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
add_report("taxa_several_parents", tree_issues,
           "Taxa that end up with more than one parent lineage in the FASTA.")
if (nrow(tree_issues) > 0) {
  note(n_distinct(tree_issues$taxon), " taxa have more than one parent lineage",
       " (report_issues_*.xlsx: taxa_several_parents).")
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

write_reports(out(paste0("report_issues_", db_version, ".xlsx")))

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
           out(paste0("README_run_summary_", db_version, ".txt")))
message("\nDone. See ", out(paste0("README_run_summary_", db_version, ".txt")))
