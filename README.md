# make diatbarcode fasta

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

R ≥ 4.0 with the packages `readxl`, `dplyr`, `stringr`, `purrr`, `tibble`,
`tidyr` (CRAN) and `Biostrings` (Bioconductor). `dada2` is optional and is
used only for the self-check at the end.

```r
install.packages(c("readxl", "dplyr", "stringr", "purrr", "tibble", "tidyr"))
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
   lineage is cut at the lowest rank they all agree on, and DADA2 reports the
   ranks below that as `NA`.
6. Writes the FASTA files and the reports.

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
| `RUN_DADA2_CHECK` | `TRUE` | Assign a sample of reference sequences back to check the files |

## Outputs

| File | Use |
|---|---|
| `<db>_tax_assign_dada2.fa` | Reference for `assignTaxonomy()` (main output) |
| `<db>_tax_withAMBIGUITIES_assign_dada2.fa` | Experimental: shared sequences are labelled `name1__OR__name2` |
| `<db>_spe_assign_dada2.fa` | Optional, for `assignSpecies()` / `addSpecies()` |
| `README_run_summary.txt` | Counts, `taxLevels`, and every fix or warning from the run |
| `report_sequence_species_conflicts.csv` | Sequences shared by more than one species, with Sequence IDs and full lineages |
| `report_near_duplicate_species_names.csv` | Names that differ only by case, spaces, `_` or `.` |
| `report_genus_name_mismatch.csv` | Species whose first word differs from the genus in the backbone |
| `taxonomic_linking_issues.csv` | Taxa with no parent, or with several parents, in the taxonomy sheets |
| `report_removed_sequences.csv`, `report_dropped_species.csv`, `report_genus_retention.csv` | Records removed by the sequence filters, and the species and genera lost as a result |
| `reference_table_unique_sequences.csv` | Everything that went into the FASTA files |

The reports use `;` as the separator (`write.csv2`).

## Self-check

On the v15.2 xlsx, with `BACKBONE = "RCM"` and `DROP_IUPAC = FALSE`:

- the script yields **the same 2,426 unique sequences** as the official
  `diat_barcode_v15_2_tax_assign_dada2.fa`;
- for sequences that belong to a single species, **2,241 of 2,250 lineage
  headers are identical**. The other 9 differ probably because names were tidied by
  hand in the official file.

On v16.3 (default settings) it yields 2,641 unique sequences. Assigning 300
reference sequences back with DADA2 1.30 gave the expected genus in 99.3% of
cases. That only checks that DADA2 reads the files correctly; it is not an
accuracy estimate.

## Remarks for curation

Most conflicts in the reports come back with every release unless the records
are corrected in the xlsx itself. Fixing them only in the FASTA means redoing
the work each time. AI suggested to use the reports as follows: run the
script, review the reports, edit `sequences_info` or the taxonomy sheets, then
run the script again. Perhaps we will come with a more efficient way.

## Data and citation

This repository contains no Diat.barcode data. Download the database from its
official repository, and cite it as its authors ask (see the `citations` sheet
of the xlsx).
