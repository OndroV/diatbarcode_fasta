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
# official "diat_barcode_v15_2_tax_assign_dada2.fa" (2,426), and the same
# lineage strings for every sequence that belongs to a single species.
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
#      no terminal gaps (fragment fully covered), optionally no internal
#      gaps, no IUPAC ambiguity codes, no homopolymer > 8 nt (as in the
#      original Rsyst/Diat.barcode procedure, doi:10.15454/HYRVUH).
#   5. Rebuilds the lineage of each species by walking up the parent chain
#      of the chosen taxonomic backbone (falling back to taxo_RCM above the
#      backbone's top rank, e.g. above phylum for taxo_Kociolek).
#   6. Dereplicates the sequences. When one sequence belongs to several
#      species:
#        - main taxonomy file: the lineage is cut at the lowest rank on
#          which all species agree (LCA). DADA2 reports the lower ranks as NA.
#        - "withAMBIGUITIES" file: the conflicting names are joined with
#          "__OR__" (experimental, kept for comparison).
#   7. Writes:
#        <db>_tax_assign_dada2.fa                  -> dada2::assignTaxonomy()
#        <db>_tax_withAMBIGUITIES_assign_dada2.fa  -> experimental alternative
#        <db>_spe_assign_dada2.fa                  -> dada2::assignSpecies() /
#                                                     dada2::addSpecies()
#      plus CSV reports (write.csv2, ";" separator) and a run summary that
#      lists the taxLevels to give to assignTaxonomy().
#
# NOTE ON THE SPECIES FILE
#   assignSpecies() reads headers as ">ID Genus epithet" (2nd and 3rd
#   whitespace-separated tokens). It does its own exact matching and already
#   handles sequences shared by several species (allowMultiple). For that
#   reason the species file is NOT dereplicated across species: it contains
#   one record per unique (sequence, species) pair. "__OR__" names must never
#   be put there, because they would be split into wrong tokens.
# ---------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(readxl)
  library(dplyr)
  library(stringr)
  library(Biostrings)
  library(purrr)
  library(tibble)
  library(tidyr)
})


# SETTINGS ####################################################################

## Path to the downloaded Diat.barcode xlsx: ####
dbfile <- "path/to/your/downloaded/2026-06-02-Diat.barcode_release-version 16.3.xlsx"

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

## Primers (Vasselon et al. 2017). The 263 bp fragment excludes them. ####
F_PRIMER <- "AGGTGAARYWAAAGGTTCWTAYTTAAA"  # Diat_rbcL_708F (mix)
R_PRIMER <- "CCTTCTAATTTACCWACWACTG"       # R3 (mix)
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

## Species file: drop records whose epithet token is uninformative for
## exact species matching ("sp.", "cf.", "aff.", ...). ####
SPE_DROP_UNNAMED <- TRUE

## Fixes for the taxo_Adl sheet of v15.x (used only with BACKBONE = "Adl").
ADL_SUBKINGDOM_NAME <- "Diatomeae"
ADL_KINGDOM_NAME    <- "Diatomista"
ADL_EMPIRE_NAME     <- "Eukaryota"

## Compress FASTA output (.fa.gz, which DADA2 reads directly) ####
COMPRESS_FASTA <- FALSE

## Run a quick DADA2 self-assignment check at the end (needs dada2) ####
RUN_DADA2_CHECK <- TRUE


# Constants ####
SEP_AMB <- "__OR__"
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

# "__OR__" lineage: at every rank, join the distinct values.
# Above species: alphabetical order, so that a given set of children always
# gets the same parent string (keeps the hierarchy a tree).
# Species: ordered by number of sequences (most frequent first).
or_lineage <- function(m, n_seq) {
  m <- as.matrix(m)
  out <- apply(m[, -ncol(m), drop = FALSE], 2,
               function(x) paste(sort(unique(x)), collapse = SEP_AMB))
  sp <- tapply(n_seq, m[, ncol(m)], sum)
  sp <- names(sort(-sp, method = "radix"))
  c(out, Species = paste(sp, collapse = SEP_AMB))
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
       " FASTA, kept in the species FASTA); ", n_distinct(lineage_problems$problem),
       " distinct problem(s) while walking the backbone (taxonomic_linking_issues.csv): ",
       paste(head(unique(lineage_problems$problem), 5), collapse = "; "))
}

# Species whose first word differs from the genus in the backbone.
# DADA2 addSpecies() requires the genus to match, so these species can never
# be assigned by addSpecies().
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


# 6. DEREPLICATE ##############################################################

seq_species <- seqs_ok %>%
  count(seq_trim, Species, name = "n_seq") %>%
  left_join(lineages, by = "Species")

groups <- seq_species %>%
  group_by(seq_trim) %>%
  # Species_all must be computed before n_seq is replaced by its sum
  summarise(Species_all = paste(Species[order(-n_seq)], collapse = SEP_AMB),
            n_species = n(), n_seq = sum(n_seq),
            all_complete = all(complete),
            .groups = "drop")

amb_seqs <- groups$seq_trim[groups$n_species > 1]

lin_lca <- seq_species %>%
  group_by(seq_trim) %>%
  group_modify(~ as_tibble(as.list(lca_lineage(.x[, RANKS])))) %>%
  ungroup()

lin_or <- seq_species %>%
  group_by(seq_trim) %>%
  group_modify(~ as_tibble(as.list(or_lineage(.x[, RANKS], .x$n_seq)))) %>%
  ungroup()

derep <- groups %>% left_join(lin_lca, by = "seq_trim")
depth <- apply(as.matrix(derep[, RANKS]), 1,
               function(x) if (anyNA(x)) which(is.na(x))[1] - 1 else length(x))
derep$resolved_to <- ifelse(depth > 0, RANKS[pmax(depth, 1)], "none")

message(sprintf("%d unique sequences; %d shared by >1 species. LCA rank of shared sequences:",
                nrow(derep), length(amb_seqs)))
print(table(factor(derep$resolved_to[derep$n_species > 1], levels = rev(RANKS))))

## Conflict report with the full lineage of every species involved ####
if (length(amb_seqs) > 0) {
  conflict_report <- seq_species %>%
    filter(seq_trim %in% amb_seqs) %>%
    left_join(derep %>% select(seq_trim, Species_all, resolved_to), by = "seq_trim") %>%
    left_join(seqs_ok %>% group_by(seq_trim, Species) %>%
                summarise(seq_ids = paste(seq_id, collapse = ","), .groups = "drop"),
              by = c("seq_trim", "Species")) %>%
    mutate(seq_group = match(seq_trim, amb_seqs)) %>%
    arrange(seq_group, desc(n_seq)) %>%
    select(seq_group, Species_all, resolved_to, Species, n_seq, seq_ids,
           all_of(rev(RANKS[-length(RANKS)])), seq_trim)
  write.csv2(conflict_report, out("report_sequence_species_conflicts.csv"), row.names = FALSE)
  deep <- derep %>% filter(n_species > 1, match(resolved_to, RANKS) < match("Family", RANKS))
  note(length(amb_seqs), " sequences are shared by >1 species (report_sequence_species_conflicts.csv); ",
       nrow(deep), " of them across families or higher ranks (likely misidentified records): ",
       paste(head(deep$Species_all, 10), collapse = " | "))
}


# 7. CONSISTENCY CHECKS #######################################################

final_lca <- derep %>% filter(all_complete)
final_or  <- lin_or %>% semi_join(final_lca, by = "seq_trim")

tree_issues <- check_tree(final_lca, RANKS)
if (nrow(tree_issues) > 0) {
  write.csv2(tree_issues, out("report_taxa_with_several_parents.csv"), row.names = FALSE)
  note(n_distinct(tree_issues$taxon), " taxa have more than one parent lineage",
       " (report_taxa_with_several_parents.csv).")
}

stopifnot(!anyDuplicated(final_lca$seq_trim),
          !DROP_IUPAC || all(str_detect(final_lca$seq_trim, "^[ACGT]+$")))


# 8. EXPORT FASTA #############################################################

fa_ext <- if (COMPRESS_FASTA) ".fa.gz" else ".fa"
write_fa <- function(seqs, headers, file) {
  dna <- DNAStringSet(seqs)
  names(dna) <- headers
  writeXStringSet(dna, out(file), format = "fasta", compress = COMPRESS_FASTA,
                  width = 20000)
  message("Wrote ", length(dna), " records to ", out(file))
  invisible(out(file))
}

## 8a. assignTaxonomy, LCA-resolved (recommended) ####
f_tax <- write_fa(final_lca$seq_trim, tax_string(final_lca, RANKS),
                  paste0(db_stem, "_tax_assign_dada2", fa_ext))

## 8b. assignTaxonomy, "__OR__" labels (experimental) ####
f_tax_or <- write_fa(final_or$seq_trim, tax_string(final_or, RANKS),
                     paste0(db_stem, "_tax_withAMBIGUITIES_assign_dada2", fa_ext))

## 8c. assignSpecies / addSpecies: one record per unique (sequence, species) ####
# Header: ">ID Genus epithet [rest of name]". The genus token is the genus
# in the lineage, so that addSpecies() can match it.
spe <- seq_species %>%
  left_join(seqs_ok %>% group_by(seq_trim, Species) %>%
              summarise(ids = paste(seq_id, collapse = ","), .groups = "drop"),
            by = c("seq_trim", "Species")) %>%
  mutate(Genus_tok   = coalesce(Genus, word(Species, 1)),
         epithet     = str_trim(str_remove(Species, "^\\S+")),
         epithet_tok = word(epithet, 1),
         acgt_only   = str_detect(seq_trim, "^[ACGT]+$"),
         informative = !is.na(epithet_tok) & epithet_tok != "" &
                       !tolower(epithet_tok) %in% c("sp.", "sp", "spp.", "cf.", "aff.", "nov.")) %>%
  arrange(Genus_tok, Species)

# assignSpecies() does exact matching and fails on IUPAC codes in the reference
if (any(!spe$acgt_only)) {
  note(sum(!spe$acgt_only), " species-file records with IUPAC codes skipped (assignSpecies cannot use them).")
  spe <- filter(spe, acgt_only)
}
if (SPE_DROP_UNNAMED) {
  note(sum(!spe$informative), " species-file records skipped (epithet 'sp.', 'cf.', 'aff.' ...).")
  spe <- filter(spe, informative)
}
spe_ids <- paste0("DB", seq_len(nrow(spe)), "_",
                  gsub("[^A-Za-z0-9_-]", "_", word(spe$ids, 1, sep = ",")))
f_spe <- write_fa(spe$seq_trim, paste(spe_ids, spe$Genus_tok, spe$epithet),
                  paste0(db_stem, "_spe_assign_dada2", fa_ext))

## 8d. Table of everything that went into the FASTA files ####
write.csv2(derep %>% select(Species_all, n_species, n_seq, resolved_to,
                            all_of(RANKS), all_complete, seq_trim),
           out("reference_table_unique_sequences.csv"), row.names = FALSE)


# 9. OPTIONAL DADA2 SELF-CHECK ################################################
# Assigns a random subset of the reference sequences back against the new
# files. NOT an accuracy estimate (the queries are in the reference); it
# checks that DADA2 parses the files and returns the expected ranks.

if (RUN_DADA2_CHECK && requireNamespace("dada2", quietly = TRUE)) {
  set.seed(1)
  q <- final_lca[str_detect(final_lca$seq_trim, "^[ACGT]+$"), ]
  q <- q[sample(nrow(q), min(300, nrow(q))), ]
  tt <- dada2::assignTaxonomy(q$seq_trim, f_tax, taxLevels = RANKS,
                              minBoot = 50, multithread = TRUE)
  ok_genus <- mean(tt[, "Genus"] == q$Genus, na.rm = TRUE)
  tt <- dada2::addSpecies(tt, f_spe, allowMultiple = TRUE)
  message(sprintf("DADA2 self-check on %d sequences: genus agreement %.1f%%; species assigned by addSpecies: %d",
                  nrow(q), 100 * ok_genus, sum(!is.na(tt[, ncol(tt)]))))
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
             sprintf("Taxonomy FASTA records: %d; species FASTA records: %d",
                     nrow(final_lca), nrow(spe)),
             "", "Notes:", paste("-", issues)),
           out("README_run_summary.txt"))
message("\nDone. See ", out("README_run_summary.txt"))
