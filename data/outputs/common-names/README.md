# Common names for reference amplicons

The two files here are read by `assign_common_names()` (in the analysis repos' `Functions/`) to put a common name on each ASV. Rebuilt for release v2026.12 by [`code/Common names.R`](../../../code/Common%20names.R) (BINF-232).

```bash
Rscript "code/Common names.R" . _v2026.12          # write the files and the review lists
Rscript "code/Common names.R" . _v2026.12 --dry    # print the numbers, write nothing
```

## When it runs

* **Automatically**, in `foodseq_reference_pipeline.Rmd` (after the builds, before the QC gate; `UPDATE_COMMON_NAMES <- TRUE` in Configuration) and in `Extend reference.Rmd` (for the marker just extended). A failure only warns.
* **QC check 12** in `code/qc_reference_build.R` warns when a reference amplicon has no row in the file (or its primer-trimmed core lies in no row), so a skipped or forgotten run shows up. It is a WARN, not a FAIL, so that a build can be checked on its own, but these files are part of the Zenodo release package (`code/Build zenodo package.R`), so make it PASS before packaging.
* **By hand** with the commands above, for example after editing the food list.

The previous files are the source of the hand-curated names, so the script changes them in place: running it twice in a row is harmless (every row then matches itself), and if a build is abandoned afterwards, `git checkout -- data/outputs/common-names` restores them. Commit new files only after looking at the review lists.

## What is in the files

One row per **distinct reference amplicon** (the full amplicon, primer sites included; `assign_common_names()` asks whether an ASV is a substring of `asv`). The first column is an unnamed row number.

| Column | Made by | Meaning |
|---|---|---|
| `asv` | script | The reference amplicon |
| `name` | script | Lowest taxon shared by every record with this amplicon |
| `taxon` | script | The species (and subspecies) labels with this amplicon, joined by `; ` |
| `common_name` | script | Their common names from `data/inputs/human-foods.csv` (`NA` where there is none) |
| `taxa_number` (trnL) | script | Number of labels in `taxon` |
| `conventional_name` | **hand, carried** | The name the pipeline displays. Empty means no name |
| `family`, `Notes`, `genus`, `genus_conventional_name` | **hand, carried** | Curation columns; `genus` / `genus_conventional_name` give genus-level names for ambiguous ASVs |

`conventional_name` has no generating code and is never overwritten. The script carries it from the previous file, in order:

1. the old row with the identical amplicon (or, because the old file was cut a few bases differently at the primer ends, an old amplicon that contains this row's primer-trimmed core or lies inside it, if all such rows agree);
2. the old row with the identical species list;
3. a species-level name: every label in the row already has one agreed name somewhere in the old file (a subspecies of a named species, or a species that used to share a row with others), or in a hand-added row.

Hand-added rows (no `taxon`: human haplotypes, spike-ins, sequences from field data) are kept as they were; a hand-added row that lies inside a generated row also names that row's species.

## Review lists (`review/`)

| File | Contents |
|---|---|
| `<marker>_rows_needing_names.csv` | Rows with no `conventional_name`, with a draft from the species' own common name when it has exactly one |
| `<marker>_carried_names_species_changed.csv` | Rows that kept a curated name although their species list is no longer the one it was written for (species added or removed). **Check these first**: a name such as "yarrow, Indian chrysanthemum, and feverfew" may no longer cover a newly added chamomile |
| `<marker>_retired_rows.csv` | Old curated rows nothing was carried from, with whether their species are still in the reference and still named |
| `summary.csv` | The numbers for each run (appended, with a `run` column) |

The two lists that compare with the previous file (`carried_names_species_changed`, `retired_rows`) and the two flags on `rows_needing_names` (`species_new_since_previous_file`, `carried_empty`) would be wiped by a second run, because by then the previous file is the one just written. So they accumulate: a re-run adds new entries and keeps the earlier ones. Delete an entry once it has been reviewed, or delete the file to start afresh.

## Result for v2026.12

| | trnL | 12S |
|---|---|---|
| Rows | 1,101 (was 1,037) | 2,421 (was 2,169; includes 23 hand-added rows) |
| Species / labels | 1,533 (276 not in the old file) | 2,024 (416 not in the old file) |
| Rows with a `conventional_name` | 579 (was 565) | 1,603 (was 1,701) |
| Rows without | 522 (was 472) | 795 (was 468) |
| Old curated rows retired | 5 (3 whose species left the reference) | 259 (147 whose species left the reference; the rest merged into one row) |

The test that matters is what `assign_common_names()` does. Giving it one ASV per distinct primer-trimmed reference sequence (with its species in the `Species` column so sibling propagation works), the share of ASVs that get a name is:

| | old file | new file |
|---|---|---|
| trnL | 50.0% (503 of 1,005) | 50.6% (509) |
| 12S | 65.3% (1,498 of 2,293) | 65.9% (1,510) |

So the rebuild keeps every earlier name, adds the 276 + 416 new species to the files, and gives a small gain; **it does not give the missing names**, because they were never curated. About half of the trnL ASVs and a third of the 12S ASVs still have no `conventional_name`; that gap was there in the old files (472 and 468 rows). Most of the rows in `review/*_rows_needing_names.csv` have a usable draft: 425 of 522 trnL rows and 190 of 795 12S rows have exactly one species common name. Turning those drafts into `conventional_name` values is a curation decision (the drafts are the food-list names, which are not always the display name), so it is not done automatically.

For species that cannot be told apart by an amplicon, `data/outputs/indistinguishable-groups/species_groups_v2026.12.csv` has a draft `group_common_name`.
