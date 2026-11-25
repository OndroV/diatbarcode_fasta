# trace_asvs.R
#
# For each ASV, find the closest reference sequence(s) of the DADA2 FASTA
# made by make_dada2_fasta_from_xlsx_db.R, and list the original
# Diat.barcode records behind them, with their original species names.
#
# This shows which names were merged into one reference sequence, so you
# can see the alternatives behind an assignment. It is NOT a second
# classifier: assignTaxonomy() uses k-mers and bootstrapping, while this
# looks only at the closest reference(s). Always read `mismatches`: 0 means
# the ASV is identical to the reference; a few mismatches mean the ASV is
# only near it, and the names are those of its nearest neighbours.
#
# Usage:
#   source("trace_asvs.R")
#   tr <- trace_asvs(dada2::getSequences(seqtab.nochim),
#                    "diatbarcode_dada2_out/correspondence_<db>.csv")
#   write.csv2(tr, "asv_trace.csv", row.names = FALSE)
#
# Distance: mismatches (Hamming) for ASVs as long as the references;
# edit distance (base R adist) for other lengths, which is slower.

trace_asvs <- function(asvs, correspondence_file, max_mismatches = 10) {
  corr <- utils::read.csv2(correspondence_file, colClasses = "character")
  corr <- corr[corr$in_fasta == "TRUE", ]
  ref_seq <- tapply(corr$sequence, corr$ref_id, `[`, 1)
  ref_name <- tapply(corr$assigned_name, corr$ref_id, `[`, 1)
  ref_rank <- tapply(corr$assigned_rank, corr$ref_id, `[`, 1)
  # "Navicula a (3), Navicula b (1)" per reference
  ref_orig <- tapply(corr$species_original, corr$ref_id, function(x) {
    t <- sort(table(x), decreasing = TRUE)
    paste0(names(t), " (", t, ")", collapse = ", ")
  })
  ids <- names(ref_seq)
  refs <- toupper(unname(ref_seq))
  asvs <- toupper(as.character(asvs))

  # References as a matrix of characters, one per length
  by_len <- split(seq_along(refs), nchar(refs))
  mats <- lapply(by_len, function(i) do.call(rbind, strsplit(refs[i], "")))

  dist_one <- function(a) {
    d <- rep(NA_integer_, length(refs))
    key <- as.character(nchar(a))
    if (key %in% names(by_len)) {
      m <- mats[[key]]
      d[by_len[[key]]] <- rowSums(m != rep(strsplit(a, "")[[1]], each = nrow(m)))
    }
    other <- is.na(d)
    if (any(other)) d[other] <- as.integer(utils::adist(a, refs[other]))
    d
  }

  rows <- lapply(seq_along(asvs), function(k) {
    d <- dist_one(asvs[k])
    best <- min(d)
    hit <- which(d == best)
    if (best > max_mismatches) {
      return(data.frame(asv = asvs[k], mismatches = best, identity_pct = NA,
                        n_refs = 0, ref_ids = "", assigned_names = "",
                        original_names = sprintf("no reference within %d mismatches", max_mismatches)))
    }
    data.frame(
      asv            = asvs[k],
      mismatches     = best,
      identity_pct   = round(100 * (1 - best / max(nchar(asvs[k]), nchar(refs[hit[1]]))), 1),
      n_refs         = length(hit),
      ref_ids        = paste(ids[hit], collapse = ", "),
      assigned_names = paste(unique(sprintf("%s (%s)", ref_name[hit], ref_rank[hit])), collapse = ", "),
      original_names = paste(ref_orig[hit], collapse = " | "))
  })
  do.call(rbind, rows)
}
