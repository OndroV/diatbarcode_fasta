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
   `taxo_Kociolek` from v16.3).
2. Finds the 263 bp fragment in the rbcL alignment column by masking the
   primers in the `Rbcl-263bp` records.
3. Cuts that window from every aligned rbcL record. It keeps only records that
   cover the whole fragment with no gaps, no wildcard IUPAC codes and no homopolymer
   longer than 8 nt.
4. Builds each species' lineage from the chosen backbone.
5. Keeps one copy of each sequence. If several species share a sequence, the
   conflict is resolved by your input, an expert choice from an earlier release, or an automatic
   rule (see [Shared sequences and curation](#shared-sequences-and-curation)).
   DADA2 reports the ranks below the resolved one as `NA`.
6. Writes the FASTA file, a correspondence table (every record, its original
   and assigned name) and the reports.

Known quirks of specific releases (for example the new `rbcL` region label
in v16.1+, or species names that differ from the taxonomy sheets only by
case) are handled and logged. Future releases may need adjustments.

### Main settings

| Setting | Default | Meaning |
|---|---|---|
| `BACKBONE` | `"auto"` | `"Kociolek"` (default when the sheet exists, v16.3+) or `"RCM"` (layout of the official v15.2 FASTA) |
| `DROP_IUPAC` | `TRUE` | Drop records with ambiguous bases. The official v15.2 FASTA kept them. |
| `BOUNDS_OVERRIDE` | `NULL` | Set the fragment's alignment columns by hand, e.g. `c(start = 871, end = 1133)` |
| `COMPRESS_FASTA` | `FALSE` | Write `.fa.gz` |
| `RUN_DADA2_CHECK` | `TRUE` | Assign a sample of reference sequences back to check the file |
| `CONFLICT_MODE` | `"top"` | Automatic rule for shared sequences: `"top"` (most records) or `"lca"` (common rank) |
| `UNNAMED_YIELD` | `TRUE` | `sp.` / `cf.` / `aff.` records do not block a named species of the same genus |
| `CURATION_FILE` | `"curation_conflicts.xlsx"` | Your curation sheet; created on the first run. `NULL` = no curation |
| `EXPERT_FILE` | `"v9_correspondence.csv"` | Expert choices of an earlier release (e.g. v9); `NULL` or a missing file = none |

## Outputs

| File | Use |
|---|---|
| `<db>_tax_assign_dada2.fa` | Reference for `assignTaxonomy()` (the only FASTA output) |
| `README_run_summary.txt` | Counts, `taxLevels`, settings, and every fix or warning from the run |
| `report_sequence_species_conflicts.xlsx` | Sequences shared by more than one species: your input, the result and why, comparison with the expert file, Sequence IDs and lineages. Doubles as the curation sheet |
| `correspondence_<db>.csv` | One row per record: Sequence ID, reference ID, original name, assigned name and rank, how it was resolved, lineage, sequence (like `v9_correspondence.csv`) |
| `report_issues.xlsx` | All other reports, one sheet each, with an `overview` sheet (rows per report, what it shows): removed records and why, species and genera lost in the filters, taxonomy linking problems, genus/name mismatches, near-duplicate names, duplicated Sequence IDs, taxa with several parents, fragment boundaries |

The correspondence CSV uses `;` as the separator (`write.csv2`).

## Shared sequences and curation

In v16.3, 223 of the 2,641 unique sequences belong to more than one species.
Each of them is resolved by the **first rule that applies**:

1. **Your input** in the curation sheet (below).
2. **The expert choice of an earlier release** (`EXPERT_FILE`). For v9, the
   Diat.barcode team chose by hand one species for each shared sequence and
   published it as `v9_correspondence.csv` (column `species_compromise`) on
   the [INRAE page](https://carrtel-collection.hub.inrae.fr/barcoding-databases/diat.barcode/pipelines-for-metabarcoding).
   A file of another release works the same way if it has the columns
   `sequence`, `species_compromise` and `species_v<release>` (the original
   names); that release (`v9`) labels it in the reports. A choice is used only if that release already had the
   sequence in several species (so the experts really chose) and the chosen
   name is still one of the species. Where that release had only one
   species, its `species_compromise` was not a decision, so it is not used.
3. **Automatic**: records whose epithet is `sp.`, `cf.`, `aff.` (or missing)
   yield to a named species of the same genus (`UNNAMED_YIELD`; the genus is
   the one in the backbone). Then `CONFLICT_MODE` decides among the rest:
   - `"top"` (default): the species with the most records. A tie gives the
     lowest rank the tied species share.
   - `"lca"`: the lowest rank all of them share. Safer, but more reads stop
     at genus.

The sheet says for each group, in one sentence (`why`), which rule decided
and how.

In v16.3, with the defaults and the v9 file, the expert choice decides 113
shared sequences and the automatic rule 110; 187 of the 223 resolve to
species. Compared with v9,
103 shared sequences have exactly the same species as in v9, 89 changed
(species added or gone since), and 31 were not in v9. The changed and new
ones are those the experts have not seen.

The official files were curated by hand. In v9, each of the 120 shared
sequences was given one of its member species, 84 of them the one with the
most records. On v15.2, `"top"` with `UNNAMED_YIELD = TRUE` (no expert file)
reproduces 2,334 of the 2,426 official headers, against 2,280 for `"lca"`
(2,223 for `"lca"` without `UNNAMED_YIELD`).

### Curation sheet

There are two xlsx files, and only one of them is yours to edit:

| File | What it is | Edit it? |
|---|---|---|
| `curation_conflicts.xlsx` (`CURATION_FILE`, next to the script) | **Your working copy.** The script reads it at every run and never changes it. | **Yes** |
| `diatbarcode_dada2_out/report_sequence_species_conflicts.xlsx` | **Report**, rewritten at every run. It shows the result of your input and, after a new release, the new groups. | **No** (changes would be lost) |

You never edit the Diat.barcode xlsx either.

**Workflow**

1. Run the script. On the first run it creates `curation_conflicts.xlsx`.
2. Open it and read the `START_HERE` sheet. Then go through the groups in the
   `conflicts` sheet. Each group is one shared sequence; the worst conflicts
   (different families, orders, ...) come first.
   - For each group, read `group_result` (the name that goes into the FASTA)
     and `group_why` (how it was decided).
   - If you agree, do nothing.
   - If you disagree, write in the **yellow `decision` column**:
     - `keep`: this species is right. Only rows marked `keep` are used. One
       `keep` gives that species; several give the lowest rank they share
       (two *Navicula* species give *Navicula*).
     - `drop`: this record is wrong for this sequence (e.g. misidentified).
       The remaining rows are resolved by the automatic rule; the expert
       choice is then not used. Dropping every row leaves the sequence out of
       the FASTA.
   - `comment` is free text for your notes.
3. Save, and run the script again.
4. Check the new report: `group_result`, `group_why` and `role` show the
   effect of your input. Input that matches nothing any more is listed in its
   `unused_input` sheet.
5. After a new Diat.barcode release, run the script with the new xlsx; the
   report then contains your input plus the new groups. Save the report over
   your `curation_conflicts.xlsx` and continue there.

**Columns.** A banner row and the header colours separate two blocks:

- **Blue, whole group** (same value on every row of a group): `group`,
  `group_result`, `group_why`, `group_vs_v9`, `group_conflict_rank`.
  With the v9 file, `group_vs_v9` compares the sequence now with v9:
  `same species and records as in v9`, `same species as in v9; records
  changed: A 1->5`, `added since v9: …`, `v9 also had: …`, `v9 had only …
  (no expert decision)`, `sequence not in v9`. Groups that changed are the
  ones the experts did not see, or whose record counts may now speak for
  another species.
- **Green, per row** (one species): `decision` and `comment` (yellow, your
  input), `Species`, `n_seq` (its records with this sequence), `n_seq_v9`
  (the same in v9; 0 = not there), `role` (what happened to this row, e.g.
  `chosen by experts (v9)`, `not chosen by experts (v9)`, `not in v9 (new;
  experts did not see it)`, `most records`, `yields to named congener`,
  `kept by you`), then lineage, record IDs and the sequence.

Your input is matched by **sequence + species name**, not by row or group
number, so it carries over to later releases. Rows can be sorted and
filtered freely; do not change `Species` and `sequence`.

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
