# diatbarcode_fasta

AI was used to create most of the content in this repo. Features identified as useful can be 
developed further and functionality verified.

An R script that turns a **Diat.barcode** Excel release into reference FASTA
files for **DADA2**, for the rbcL 263 bp metabarcoding fragment
(primers Diat_rbcL_708F / R3, Vasselon et al. 2017).

This script was developed while waiting for v16.3 fasta (latest fasta was v15.2). 
It also writes reports that show which records need curation.

- Diat.barcode database xlsx releases: <https://doi.org/10.15454/TOMBYZ>
- Diat.barcode 263-bp rbcL fasta files: <https://doi.org/10.57745/SE6GJH>
- Another [INRAE page with info relevant here](https://carrtel-collection.hub.inrae.fr/barcoding-databases/diat.barcode/pipelines-for-metabarcoding), e.g. see its bottom for files describing the procedure in v9.
- Background discussion: [fkeck/diatbarcode#7](https://github.com/fkeck/diatbarcode/issues/7)

## Requirements

R ≥ 4.0 with the packages `readxl`, `openxlsx`, `dplyr`, `stringr`, `purrr`,
`tibble`, `tidyr` (CRAN) and `Biostrings` (Bioconductor). `dada2` is optional and is
used only for the self-check at the end.

```r
install.packages(c("readxl", "openxlsx", "dplyr", "stringr", "purrr", "tibble", "tidyr"))
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install(c("Biostrings", "dada2"))
```

## Usage

1. Download a Diat.barcode xlsx release from the
   [Dataverse page](https://doi.org/10.15454/TOMBYZ).
2. Open `make_dada2_fasta_from_xlsx_db.R` and edit the `SETTINGS` section.
   At minimum, set `dbfile` to the path of the xlsx file.
3. Run it, for example `Rscript make_dada2_fasta_from_xlsx_db.R`. A run takes
   under a minute.
4. The result can be used in DADA2 pipeline, e.g.:

```r
taxa <- assignTaxonomy(seqtab, "out/<db>_tax_assign_dada2.fa",
  taxLevels = c("Kingdom", "Subkingdom", "Phylum", "Class",
                "Order", "Family", "Genus", "Species"))
```

The exact `taxLevels` for your run are written to `README_run_summary.txt`.
They depend on the taxonomic backbone you chose.

## What the script does

1. Reads `sequences_info` and the taxonomy sheets (`taxo_RCM`, plus
   `taxo_Kociolek` from v16.3 or `taxo_Adl` up to v16.2).
2. Finds the 263 bp fragment in the rbcL alignment column by masking the
   primers in the `Rbcl-263bp` records.
3. Cuts that window from every aligned rbcL record. It keeps only records that
   cover the whole fragment with no gaps, no wildcard IUPAC codes and no homopolymer
   longer than 8 nt.
4. Builds each species' lineage from the chosen backbone.
5. Keeps one copy of each sequence. If several species share a sequence, the
   conflict is resolved by your input, the v9 expert choice, or an automatic
   rule (see [Shared sequences and curation](#shared-sequences-and-curation)).
   DADA2 reports the ranks below the resolved one as `NA`.
6. Writes the FASTA file, a correspondence table (every record, its original
   and assigned name) and the reports.

Fixes for known problems in specific releases (for example the unnamed
subkingdom in `taxo_Adl` of v15.x, or the new `rbcL` region label in v16.3)
are applied only when the problem is present, and each one is logged. For future releases, the script might need adjustments for new problems.

### Main settings

| Setting | Default | Meaning |
|---|---|---|
| `BACKBONE` | `"auto"` | `"Kociolek"` (default when the sheet exists), `"RCM"` (layout of the official v15.2 FASTA) or `"Adl"` (v15.x–v16.2, 10 ranks) |
| `DROP_IUPAC` | `TRUE` | Drop records with ambiguous bases. The official v15.2 FASTA kept them. |
| `KEEP_INFRAME_DELETIONS` | `FALSE` | Keep records whose internal gaps add up to a multiple of 3 nt |
| `BOUNDS_OVERRIDE` | `NULL` | Set the fragment's alignment columns by hand, e.g. `c(start = 871, end = 1133)` |
| `COMPRESS_FASTA` | `FALSE` | Write `.fa.gz` |
| `RUN_DADA2_CHECK` | `TRUE` | Assign a sample of reference sequences back to check the file |
| `CONFLICT_MODE` | `"top"` | Automatic rule for shared sequences: `"top"` (most records) or `"lca"` (common rank) |
| `UNNAMED_YIELD` | `TRUE` | `sp.` / `cf.` / `aff.` records do not block a named species of the same genus |
| `CURATION_FILE` | `"curation_conflicts.xlsx"` | Your curation sheet; created on the first run. `NULL` = no curation |
| `EXPERT_FILE` | `"v9_correspondence.csv"` | v9 expert choices and v9 species per sequence; `NULL` or a missing file = none |

## Outputs

| File | Use |
|---|---|
| `<db>_tax_assign_dada2.fa` | Reference for `assignTaxonomy()` (the only FASTA output) |
| `README_run_summary.txt` | Counts, `taxLevels`, settings, and every fix or warning from the run |
| `report_sequence_species_conflicts.xlsx` | Sequences shared by more than one species: your input, the result and why, comparison with v9, Sequence IDs and lineages. Doubles as the curation sheet |
| `correspondence_<db>.csv` | One row per record: Sequence ID, reference ID, original name, assigned name and rank, how it was resolved, lineage, sequence (like `v9_correspondence.csv`). Input of `trace_asvs.R` |
| `report_near_duplicate_species_names.csv` | Names that differ only by case, spaces, `_` or `.` |
| `report_genus_name_mismatch.csv` | Species whose first word differs from the genus in the backbone |
| `taxonomic_linking_issues.csv` | Taxa with no parent, or with several parents, in the taxonomy sheets |
| `report_removed_sequences.csv`, `report_dropped_species.csv`, `report_genus_retention.csv` | Records removed by the sequence filters, and the species and genera lost as a result |

The CSV reports use `;` as the separator (`write.csv2`).

## Shared sequences and curation

In v16.3, 223 of the 2,641 unique sequences belong to more than one species.
Each of them is resolved by the **first rule that applies**:

1. **Your input** in the curation sheet (below).
2. **The v9 expert choice** (`EXPERT_FILE`). For v9, the Diat.barcode team
   chose by hand one species for each shared sequence (column
   `species_compromise` of `v9_correspondence.csv`, from the
   [INRAE page](https://carrtel-collection.hub.inrae.fr/barcoding-databases/diat.barcode/pipelines-for-metabarcoding)).
   It is used only if v9 already had that sequence in several species (so
   the experts really chose) and the chosen name is still one of the
   species. Where v9 had only one species, its `species_compromise` was not a
   decision, so it is not used.
3. **Automatic**: records whose epithet is `sp.`, `cf.`, `aff.` (or missing)
   yield to a named species of the same genus (`UNNAMED_YIELD`; the genus is
   the one in the backbone). Then `CONFLICT_MODE` decides among the rest:
   - `"top"` (default): the species with the most records. A tie gives the
     lowest rank the tied species share.
   - `"lca"`: the lowest rank all of them share. Safer, but more reads stop
     at genus.

The sheet says for each group, in one sentence (`why`), which rule decided
and how.

In v16.3, with the defaults, the v9 choice decides 113 shared sequences and
the automatic rule 110; 187 of the 223 resolve to species. Compared with v9,
103 shared sequences have exactly the same species as in v9, 89 changed
(species added or gone since), and 31 were not in v9. The changed and new
ones are those the experts have not seen.

The official files were curated by hand. In v9, each of the 120 shared
sequences was given one of its member species, 84 of them the one with the
most records. On v15.2, `"top"` with `UNNAMED_YIELD = TRUE` (no expert file)
reproduces 2,334 of the 2,426 official headers, against 2,280 for `"lca"`
(2,223 for `"lca"` without `UNNAMED_YIELD`).

### Curation sheet

You never edit the Diat.barcode xlsx. Instead:

1. Run the script. If `CURATION_FILE` does not exist yet, it is created from
   `report_sequence_species_conflicts.xlsx`.
2. Open it. Rows with the same `group` share one sequence; the worst
   conflicts (highest rank) come first. Read `result` and `why`. Where you
   disagree, write in the **yellow `decision` column**:
   - `keep`: this species is right. Only the rows marked `keep` are used.
     One `keep` gives that species; several give the lowest rank they share
     (e.g. two *Navicula* species give *Navicula*).
   - `drop`: this record is wrong for this sequence (e.g. misidentified). The
     other rows are then resolved by the automatic rule; the v9 choice is no
     longer used for that group. Dropping every row leaves the sequence out
     of the FASTA.

   `comment` is free text. Read-only columns: `role` (what happened to each
   row), `v9_comparison` (`same species as in v9`, `new since v9: …`,
   `v9 had only …`, `not in v9`). The `how_to` sheet in the file explains the
   same.
3. Run the script again.

Your input is matched by **sequence + species name**, not by row or group
number, so it carries over to later releases. The report written by each run
copies your input and lists input that no longer matches anything in the
`unused_input` sheet (for example a record corrected in the new release).
Save that report as your next `CURATION_FILE` to also get the conflicts of a
new release.

## Tracing ASVs back to the original records

`assignTaxonomy()` gives one name per ASV. To see which original records and
names stand behind it, `trace_asvs.R` finds for **every ASV** the closest
reference sequence(s) and lists their original species names:

```r
source("trace_asvs.R")
tr <- trace_asvs(dada2::getSequences(seqtab.nochim),
                 "diatbarcode_dada2_out/correspondence_<db>.csv")
```

Each row gives the number of `mismatches` to the closest reference(s), the
identity, the reference IDs, the names in the FASTA, and the original names
with their number of records, e.g.
`Navicula ramosissima (5), Navicula rhynchocephala var. hankensis (1), Navicula sp. (1)`.
With 0 mismatches the ASV is identical to the reference. With a few
mismatches the names are those of its nearest neighbours, which is useful
context but not an identification. ASVs more than `max_mismatches` (10)
away get no names. Expect about 30 s per 3,000 ASVs.

## Self-check

On the v15.2 xlsx, with `BACKBONE = "RCM"`, `DROP_IUPAC = FALSE`,
`CONFLICT_MODE = "lca"`, `UNNAMED_YIELD = FALSE` and no expert file, the
script yields **the same 2,426 unique sequences** as the official
`diat_barcode_v15_2_tax_assign_dada2.fa`. For how the headers compare, see
above.

On v16.3 it yields 2,641 unique sequences. With the defaults, assigning 300
reference sequences back with DADA2 1.30 gave the expected genus in
99.0% of cases and the expected species in 94.4%. That only checks that DADA2 reads
the file correctly; it is not an accuracy estimate.

## Data and citation

This repository contains no Diat.barcode data. Download the database from its
official repository, and cite it as its authors ask (see the `citations` sheet
of the xlsx).
