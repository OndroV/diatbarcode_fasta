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
taxa <- assignTaxonomy(seqtab, "diatbarcode_dada2_v16.3/<db>_tax_assign_dada2.fa",
  taxLevels = c("Kingdom", "Subkingdom", "Phylum", "Class",
                "Order", "Family", "Genus", "Species"))
```

The exact `taxLevels` for your run are written to `README_run_summary_<release>.txt`.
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
| `outdir` | `NULL` | Output folder; `NULL` = `diatbarcode_dada2_<release>`, e.g. `diatbarcode_dada2_v16.3` (the release is read from the xlsx file name) |
| `BOUNDS_OVERRIDE` | `NULL` | Set the fragment's alignment columns by hand, e.g. `c(start = 871, end = 1133)` |
| `COMPRESS_FASTA` | `FALSE` | Write `.fa.gz` |
| `RUN_DADA2_CHECK` | `TRUE` | Assign a sample of reference sequences back to check the file |
| `CONFLICT_MODE` | `"top"` | Automatic rule for shared sequences: `"top"` (most records) or `"lca"` (common rank) |
| `UNNAMED_YIELD` | `TRUE` | `sp.` / `cf.` / `aff.` records do not block a named species of the same genus |
| `CURATION_FILE` | `"curation_conflicts.xlsx"` | Your curation sheet; created on the first run. `NULL` = no curation |
| `EXPERT_FILE` | `"v9_correspondence.csv"` | Expert choices of an earlier release (e.g. v9); `NULL` or a missing file = none |

## Outputs

All outputs go to a folder named after the release, e.g.
`diatbarcode_dada2_v16.3/`, and carry the release in their names, so runs on
different releases do not overwrite each other.

| File | Use |
|---|---|
| `<db>_tax_assign_dada2.fa` | Reference for `assignTaxonomy()` (the only FASTA output) |
| `README_run_summary_<release>.txt` | Counts, `taxLevels`, settings, and every fix or warning from the run |
| `report_sequence_species_conflicts_<release>.xlsx` | Snapshot of the conflicts of this release, same layout as the curation file. For reading or sending to others; the script does not read it |
| `report_issues_<release>.xlsx` | All other reports, one sheet each, with an `overview` sheet (rows per report, what it shows): removed records and why, species and genera lost in the filters, taxonomy linking problems, genus/name mismatches, near-duplicate names, duplicated Sequence IDs, taxa with several parents, fragment boundaries |

Next to the script, the script also keeps your curation file
(`curation_conflicts.xlsx`, see below).

## Shared sequences and curation

In v16.3, 223 of the 2,641 unique sequences belong to more than one species.
Each of them is resolved by the **first rule that applies**:

1. **The curation file** (below): `keep` / `drop` in its `decision` column.
2. **The expert choice of an earlier release** (`EXPERT_FILE`). For v9, the
   Diat.barcode team chose by hand one species for each shared sequence and
   published it as `v9_correspondence.csv` (column `species_compromise`) on
   the [INRAE page](https://carrtel-collection.hub.inrae.fr/barcoding-databases/diat.barcode/pipelines-for-metabarcoding).
   A file of another release works the same way if it has the columns
   `sequence`, `species_compromise` and `species_v<release>` (the original
   names); that release (`v9`) labels it in the reports. A choice is used
   only if that release already had the sequence in several species (so the
   experts really chose) and the chosen name is still one of the species.
   Where that release had only one species, its `species_compromise` was not
   a decision, so it is not used.

   **Exception:** if the record counts changed since that release and the
   automatic rule (3) now gives a different single species, that species is
   used instead; `role` and `why` say so. Example:
   v9 experts chose *Gomphoneis minuta* (6 records then); in v16.3 it has 1
   record and the new *Gomphadelpha kociolekii* has 10, so *G. kociolekii* is
   used (mark *G. minuta* `keep` to keep the experts' choice). If nothing
   changed, the expert choice stays even where it is not the species with
   the most records (21 groups in v16.3).
3. **Automatic**: records whose epithet is `sp.`, `cf.`, `aff.` (or missing)
   yield to a named species of the same genus (`UNNAMED_YIELD`; the genus is
   the one in the backbone). Then `CONFLICT_MODE` decides among the rest:
   - `"top"` (default): the species with the most records. A tie gives the
     lowest rank the tied species share.
   - `"lca"`: the lowest rank all of them share. Safer, but more reads stop
     at genus.

The sheet says for each group, in one sentence (`why`), which rule decided
and how.

In v16.3, with the defaults and the v9 file, the expert choice decides 100
shared sequences, 13 go against it because the records changed, and the
automatic rule decides 110; 187 of the 223 resolve
to species. Compared with v9: 72 shared sequences have the same species and
records, 29 the same species but other record counts, 21 have species added
or gone, 70 had only one species in v9, and 31 are not in v9. All but the
first 72 are groups the experts have not seen in their current form.

The official files were curated by hand. In v9, each of the 120 shared
sequences was given one of its member species, 84 of them the one with the
most records. On v15.2, `"top"` with `UNNAMED_YIELD = TRUE` (no expert file)
reproduces 2,334 of the 2,426 official headers, against 2,280 for `"lca"`
(2,223 for `"lca"` without `UNNAMED_YIELD`).

### Curation file

Curation input goes into **one file, `curation_conflicts.xlsx`**
(`CURATION_FILE`, next to the script):

- **Only `decision` and `comment` can be edited.** The rest of the
  `conflicts` sheet is locked (sheet protection without password; it can be
  lifted under Review > Unprotect sheet, but should not be needed). Filtering
  works; sorting does not, because the sheet is locked.
- **The script rewrites the file only when something changed** (input,
  release, expert file, settings that change the results). It keeps
  `decision` and `comment`, updates every other column and adds the groups
  of a new release. The old version is first copied to
  `curation_backups/curation_conflicts_<date>_<time>.xlsx`, so every
  earlier state can be recovered.
- If the file is open in a spreadsheet program, the script uses its input
  but does not rewrite it, and says so. Close the file before running the
  script.

The script never writes to the Diat.barcode xlsx (`dbfile`), and you do not
need to edit it either. The snapshot
`report_sequence_species_conflicts_<release>.xlsx` in the output folder has
the same layout but is not read by the script; edits there are lost.

**Workflow**

1. Run the script. On the first run it creates `curation_conflicts.xlsx`.
2. Open it and read the `START_HERE` sheet. Then go through the groups in the
   `conflicts` sheet. Each group is one shared sequence; the worst conflicts
   (different families, orders, ...) come first.
   - For each group, read `result` (the name that goes into the FASTA) and
     `why` (how it was decided).
   - If you agree, do nothing.
   - If you disagree, write in the **yellow `decision` column**:
     - `keep`: this species is right. Only rows marked `keep` are used. One
       `keep` gives that species; several give the lowest rank they share
       (two *Navicula* species give *Navicula*).
     - `drop`: this record is wrong for this sequence (e.g. misidentified).
       The remaining rows are resolved by the automatic rule; the expert
       choice is then not used. Dropping every row leaves the sequence out of
       the FASTA.
   - `comment` is free text for your notes. Only `decision` and `comment`
     are kept from run to run.
3. Save and close the file, and run the script again.
4. Open the updated file: `result`, `why` and `role` show the effect of your
   input. Input that no longer matches anything (e.g. a record corrected in a
   new release) is kept in its `unused_input` sheet, and is used again if
   the match comes back.
5. For a new Diat.barcode release, set `dbfile` to the new xlsx and run the
   script with the **same curation file** (and the same `EXPERT_FILE`). The
   decisions carry over wherever the same sequence + species still
   conflict, and the new groups are added.

**Tracing decisions across releases.** The script fills in three columns:
`decided_in` (the release in which a row's decision was entered or last
changed), `first_seen` (the release in which the row first appeared in the
curation file) and `n_seq_at_decision` (in a decided group, each row's
record count when a decision or comment of the group was last changed).
If a decided group gains species or its record counts change, the affected
rows say so in `role` (`new since the decision (v15.2)`, `records changed
since the decision (1 -> 2)`) and `why` lists them. To confirm the group as
it is now, change a decision or write a comment in it (e.g. `checked
v16.3`); the current counts then become the new reference.

The whole-group column **`review`** (next to `group`) sums this up for the
curator of a new release; filter on it first:

| `review` | Meaning |
|---|---|
| `new in v16.3` | The group is new in the curation file |
| `species added in v16.3` | An undecided group gained species |
| `species added after the decision (v15.2): review` | A decided group gained species the decision did not consider: look at it even though it has a decision |
| `records changed after the decision (v15.2): review` | In a decided group, record counts changed (see `n_seq_at_decision`) |
| `decided (v15.2)` | Decided in that release, nothing changed since |
| `unchanged since v15.2` | Undecided, no change since that release |

**Columns.** A banner row above the column names says which columns describe
the **whole group** (same value on all its rows) and which ones the **single
row** (one species):

- Whole group: `group`, `review` (see above), `result` (bold), `why`, `expert_comparison` (this sequence
  now vs in the expert file, e.g. `same species and records as in v9`,
  `records changed: A 1->5`, `added since v9: …`, `v9 also had: …`,
  `v9 had only …`, `sequence not in v9`), `conflict_rank`, `sequence`.
- Per row: `decision` and `comment` (yellow, your input), `decided_in`,
  `Species`, `n_seq`
  (its records with this sequence), `n_seq_v9` (the same in v9; 0 = not
  there), `first_seen`, `n_seq_at_decision`, `role` (what happened to this row, e.g. `chosen by experts (v9)`,
  `not chosen by experts (v9)`, `not in v9 (new; experts did not see it)`,
  `most records now (10); experts (v9) chose …`, `most records`, `yields to named congener`,
  `kept (curation file)`), lineage, `seq_ids`. The `columns` sheet of the
  file lists every column with all its possible values.

Input is matched by **sequence + species name**, not by row or group
number, so it carries over to later releases.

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
