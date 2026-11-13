# Common names for reference amplicons

The two files here are read by `assign_common_names()` (in the analysis repos' `Functions/`) to put a common name on each ASV. Rebuilt for release v2026.12 by [`code/Common names.R`](../../../code/Common%20names.R) (BINF-232).

```bash
Rscript "code/Common names.R" . _v2026.12          # write the files and the review lists
Rscript "code/Common names.R" . _v2026.12 --dry    # print the numbers, write nothing
```

## When it runs

* **Automatically**, in `foodseq_reference_pipeline.Rmd` (after the builds, before the QC gate; `UPDATE_COMMON_NAMES <- TRUE` in Configuration) and in `Extend reference.Rmd` (for the marker just extended). A failure only warns.
* **QC check 12** in `code/qc_reference_build.R` **fails** when a reference amplicon has no row in the file (or its primer-trimmed core lies in no row), or the file is missing, so a skipped or forgotten run cannot reach a release: these files are part of the Zenodo release package (`code/Build zenodo package.R`). Fix it by running the script.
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
| `conventional_name` | **hand, carried**, or generated | The name the pipeline displays. Empty means no name |
| `family`, `Notes`, `genus`, `genus_conventional_name` | **hand, carried** | Curation columns; `genus` / `genus_conventional_name` give genus-level names for ambiguous ASVs |
| `name_source` | script | `curated` (carried from the previous file), `generated from members` (see below) or empty (no name) |

A curated `conventional_name` has no generating code and is never overwritten. The script carries it from the previous file, in order:

1. the old row with the identical amplicon (or, because the old file was cut a few bases differently at the primer ends, an old amplicon that contains this row's primer-trimmed core or lies inside it, if all such rows agree);
2. the old row with the identical species list;
3. a species-level name: every label in the row already has one agreed name somewhere in the old file (a subspecies of a named species, or a species that used to share a row with others), or in a hand-added row.

Hand-added rows (no `taxon`: human haplotypes, spike-ins, sequences from field data) are kept as they were; a hand-added row that lies inside a generated row also names that row's species.

### Names generated from the members

A row of several species (species that cannot be told apart with this amplicon) with no curated name gets one built from the members' common names, by the rule in `code/functions/compose_group_name.R`, the same rule that names the groups in `data/outputs/indistinguishable-groups/`: a shared name or last word where the members agree, otherwise their names listed ("shad, menhaden, herring, alewife, and american shad"), cut to six with "and other <taxon>" when there are more. `name_source` is `generated from members` for these rows, they are listed in `review/<marker>_generated_names.csv` with the rule that applied, and they are **re-derived on every run and never carried forward**, so they follow the species list and are not mistaken for curation. To replace one, write the name in `conventional_name` and set `name_source` to `curated`.

## Review lists (`review/`)

| File | Contents |
|---|---|
| `<marker>_rows_needing_names.csv` | Rows still with no `conventional_name` (nearly all single-species rows), with a draft from the species' own common name when it has exactly one |
| `<marker>_generated_names.csv` | Rows whose name was generated from the members, with the rule that applied. Rewritten on every run |
| `<marker>_carried_names_species_changed.csv` | Rows that kept a curated name although their species list is no longer the one it was written for (species added or removed). **Check these first**: a name such as "yarrow, Indian chrysanthemum, and feverfew" may no longer cover a newly added chamomile |
| `<marker>_retired_rows.csv` | Old curated rows nothing was carried from, with whether their species are still in the reference and still named |
| `summary.csv` | The numbers for each run (appended, with a `run` column) |

The two lists that compare with the previous file (`carried_names_species_changed`, `retired_rows`) and the two flags on `rows_needing_names` (`species_new_since_previous_file`, `carried_empty`) would be wiped by a second run, because by then the previous file is the one just written. So they accumulate: a re-run adds new entries and keeps the earlier ones. Delete an entry once it has been reviewed, or delete the file to start afresh.

## Result for v2026.12

| | trnL | 12S |
|---|---|---|
| Rows | 1,101 (was 1,037) | 2,421 (was 2,169; includes 23 hand-added rows) |
| Species / labels | 1,533 (276 not in the old file) | 2,024 (416 not in the old file) |
| Rows with a `conventional_name` | 666: 579 curated, 87 generated (was 565) | 1,616: 1,603 curated, 13 generated (was 1,701) |
| Rows without | 435 (was 472) | 782 (was 468) |
| Old curated rows retired | 5 (3 whose species left the reference) | 259 (147 whose species left the reference; the rest merged into one row) |

The test that matters is what `assign_common_names()` does. Giving it one ASV per distinct primer-trimmed reference sequence (with its species in the `Species` column so sibling propagation works), the share of ASVs that get a name is:

| | old file | new file |
|---|---|---|
| trnL | 50.0% (503 of 1,005) | 58.9% (592) |
| 12S | 65.3% (1,498 of 2,293) | 66.4% (1,522) |

The rebuild keeps every earlier name and adds the 276 + 416 new species to the files. Naming the multi-species rows from their members is what lifts trnL by eight points (87 rows). What is still empty is almost entirely single-species rows: 433 of the 435 trnL rows and 778 of the 782 12S rows. 404 trnL and 182 12S rows have exactly one food-list common name, which `review/*_rows_needing_names.csv` offers as a draft; 31 trnL and 600 12S rows have no common name for any of their species in the food list. Turning single-name drafts into `conventional_name` values is a curation decision (the food-list name is not always the display name), so it is not done automatically.

For the species that share an amplicon, `data/outputs/indistinguishable-groups/species_groups_v2026.12.csv` has `group_common_name`, made by the same rule.
