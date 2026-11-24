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
   conflict is resolved by your curation sheet, or else by `CONFLICT_MODE`
   (see [Shared sequences and curation](#shared-sequences-and-curation)).
   DADA2 reports the ranks below the resolved one as `NA`.
6. Writes the FASTA file and the reports.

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
| `CONFLICT_MODE` | `"lca"` | How shared sequences are resolved when you gave no input: `"lca"`, `"top"` or `"consensus"` |
| `CONSENSUS_MIN` | `0.8` | For `"consensus"`: share of records that must agree on a name |
| `UNNAMED_YIELD` | `TRUE` | `sp.` / `cf.` / `aff.` records do not block a named species of the same genus |
| `CURATION_FILE` | `"curation_conflicts.xlsx"` | Your curation sheet; created on the first run. `NULL` = no curation |

## Outputs

| File | Use |
|---|---|
| `<db>_tax_assign_dada2.fa` | Reference for `assignTaxonomy()` (the only FASTA output) |
| `README_run_summary.txt` | Counts, `taxLevels`, settings, and every fix or warning from the run |
| `report_sequence_species_conflicts.xlsx` | Sequences shared by more than one species, with your input, the result, Sequence IDs and full lineages. Doubles as the curation sheet |
| `report_near_duplicate_species_names.csv` | Names that differ only by case, spaces, `_` or `.` |
| `report_genus_name_mismatch.csv` | Species whose first word differs from the genus in the backbone |
| `taxonomic_linking_issues.csv` | Taxa with no parent, or with several parents, in the taxonomy sheets |
| `report_removed_sequences.csv`, `report_dropped_species.csv`, `report_genus_retention.csv` | Records removed by the sequence filters, and the species and genera lost as a result |
| `reference_table_unique_sequences.csv` | Everything that went into the FASTA files |

The CSV reports use `;` as the separator (`write.csv2`).

## Shared sequences and curation

In v16.3, 223 of the 2,641 unique sequences belong to more than one species.
The script resolves each of them in three steps:

1. **Your input**, from the curation sheet (below), if there is any.
2. **Unnamed records yield** (`UNNAMED_YIELD = TRUE`): records whose epithet
   is `sp.`, `cf.`, `aff.` (or missing) are left out of the conflict when a
   named species of the same genus shares the sequence. `Navicula sp.` +
   `Navicula cryptocephala` then gives `Navicula cryptocephala`, not just
   `Navicula`. The genus is the one in the backbone, so `Pseudostaurosira sp.`
   counts as a congener of `Staurosira` species. In v16.3 this takes 73 shared
   sequences from genus to species level.
3. **`CONFLICT_MODE`** for the species that are left:
   - `"lca"` (default): the lowest rank all of them agree on.
   - `"top"`: the species with the most records; a tie falls back to `"lca"`.
     It assigns more reads to species, but also assigns more of them wrongly.
   - `"consensus"`: rank by rank from the top, a name is kept if at least
     `CONSENSUS_MIN` of the records agree on it. It sits between the other
     two, and one stray misidentified record no longer cuts the lineage back
     to phylum.

The official files were curated by hand. For v9, the
`v9_correspondence.csv` shows that each of the 120 shared sequences was given
one of its member species, 84 of them the one with the most records. On
v15.2, `"top"` with `UNNAMED_YIELD = TRUE` reproduces 2,334 of the 2,426
official headers, against 2,280 for `"lca"` (2,223 for `"lca"` without
`UNNAMED_YIELD`).

### Curation sheet

You never edit the Diat.barcode xlsx. Instead:

1. Run the script. If `CURATION_FILE` does not exist yet, it is created from
   `report_sequence_species_conflicts.xlsx`.
2. Open it. There is one row per species per shared sequence, and rows with
   the same `group` share a sequence. The worst conflicts (highest rank)
   come first. Fill in the **yellow columns** only where you disagree with
   `result`:
   - `decision`: `keep` (this species is right; other rows of the group
     without `keep` are ignored) or `drop` (this record is wrong for this
     sequence). Dropping every row of a group leaves the sequence out.
   - `group_mode`: `lca`, `top` or `consensus` for this group only.
   - `comment`: free text.

   `used`, `result` and `default_result` show what the script did with each
   row, and what it would do without your input. The `how_to` sheet in the
   file explains the same.
3. Run the script again.

Your input is matched by **sequence + species name**, not by row or group
number, so it carries over to later releases. The report written by each run
copies your input, marks conflicts that are not in your file yet as `new`,
and lists input that no longer matches anything in the `unused_input` sheet
(for example a record corrected in the new release). You can save that
report as your next `CURATION_FILE`.

## Self-check

On the v15.2 xlsx, with `BACKBONE = "RCM"`, `DROP_IUPAC = FALSE` and
`UNNAMED_YIELD = FALSE`, the script yields **the same 2,426 unique sequences**
as the official `diat_barcode_v15_2_tax_assign_dada2.fa`. For how the headers
compare, see above.

On v16.3 (default settings) it yields 2,641 unique sequences. Assigning 300
reference sequences back with DADA2 1.30 gave the expected genus in 99.0% of
cases and the expected species in 95.9%. That only checks that DADA2 reads the
file correctly; it is not an accuracy estimate.

## Data and citation

This repository contains no Diat.barcode data. Download the database from its
official repository, and cite it as its authors ask (see the `citations` sheet
of the xlsx).
