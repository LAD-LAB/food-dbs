# Common names for reference amplicons

The two files here are read by `assign_common_names()` (in the analysis repos' `Functions/`) to put a common name on each ASV. Rebuilt for release v2026.12 by [`code/Common names.R`](../../../code/Common%20names.R).

```bash
Rscript "code/Common names.R" . _v2026.12          # write the files and the review lists
Rscript "code/Common names.R" . _v2026.12 --dry    # print the numbers, write nothing
Rscript "code/Fine common names.R" .               # then: species-level 12S names from GBIF (--dry, --offline)
```

## Column names (changed 2026-12)

The columns were renamed so the file matches the phyloseq output, where `assign_common_names()` already writes a `common_name` column:

| Until v2026.11 | Now |
|---|---|
| `common_name` (every species' name from the food list; never read by the function) | *(removed)* |
| `conventional_name` (hand-curated, what the function read) | `common_name` |
| *(none)* | `common_name_broad` |
| `genus_conventional_name` (trnL) | `genus_common_name` |

The list of every species' name is not in the files: nothing read it. It is still built from the food list on each run and shown as `all_common_names` in two review lists (`<marker>_rows_needing_names.csv` and `<marker>_rows_needing_common_name_broad.csv`).

`code/Common names.R` reads a previous file in the old layout through this mapping, so earlier releases still carry forward. **The copies of `assign_common_names()` released before this change read `conventional_name` and cannot use these files**; the function still has to be updated (not done yet) to read the new layout, and should keep accepting the old one, recognised by its `conventional_name` column.

## When it runs

* **Automatically**, in `foodseq_reference_pipeline.Rmd` (after the builds, before the QC gate; `UPDATE_COMMON_NAMES <- TRUE` in Configuration) and in `Extend reference.Rmd` (for the marker just extended). A failure only warns. Both then run `code/Fine common names.R` for 12S (`LOOKUP_FINE_NAMES`; see "Fine-grained names" below).
* **QC check 12** in `code/qc_reference_build.R` **fails** when a reference amplicon has no row in the file (or its primer-trimmed core lies in no row), or the file is missing, so a skipped or forgotten run cannot reach a release: these files are part of the Zenodo release package (`code/Build zenodo package.R`). Fix it by running the script.
* **QC check 14** fails when the file has no `common_name_broad` column and warns when named rows are still without one.
* **By hand** with the commands above, for example after editing the food list.

The previous files are the source of the hand-curated names, so the script changes them in place: running it twice in a row is harmless (every row then matches itself), and if a build is abandoned afterwards, `git checkout -- data/outputs/common-names` restores them. Commit new files only after looking at the review lists.

## What is in the files

One row per **distinct reference amplicon** (the full amplicon, primer sites included; `assign_common_names()` asks whether an ASV is a substring of `asv`). The first column is an unnamed row number.

| Column | Made by | Meaning |
|---|---|---|
| `asv` | script | The reference amplicon |
| `name` | script | Lowest taxon shared by every record with this amplicon |
| `taxon` | script | The species (and subspecies) labels with this amplicon, joined by `; ` |
| `taxa_number` (trnL) | script | Number of labels in `taxon` |
| `common_name` | **hand, carried**, or generated | The **fine-grained** name: one species, or the species this amplicon cannot tell apart. This is what `assign_common_names()` copies into the phyloseq `common_name` column. Empty means no name (rows with no name yet hold their scientific name, see `name_source`) |
| `common_name_broad` | **hand, carried**, or generated | The **broad** name for plotting ("catfish", "wrasse"); several fine names may share one. A species the amplicon can tell apart keeps its own `common_name`, and the grouping is done here instead. For rows whose `common_name` is already a broad curated name, the two are the same. Empty with a `common_name` set means the broad name is still to be decided (listed in `review/<marker>_rows_needing_common_name_broad.csv`). **Not yet added to the phyloseq by `assign_common_names()`**: that needs a change in foodseq.tools |
| `family`, `Notes`, `genus`, `genus_common_name` | **hand, carried** | Curation columns; `genus` / `genus_common_name` give genus-level names for ambiguous ASVs |
| `name_source` | script | `curated` (carried from the previous file), `sourced from GBIF` (an English name looked up on GBIF and applied after review; carried forward with its label like a curated name), `generated from members` (see below), `scientific name placeholder` (a row with no name yet: both name columns hold its scientific name, re-derived on every run so a real name replaces it) or empty (a hand-added row with no name) |

A curated `common_name` has no generating code and is never overwritten. The script carries it from the previous file, in order:

1. the old row with the identical amplicon (or, because the old file was cut a few bases differently at the primer ends, an old amplicon that contains this row's primer-trimmed core or lies inside it, if all such rows agree);
2. the old row with the identical species list;
3. a species-level name: every label in the row already has one agreed name somewhere in the old file (a subspecies of a named species, or a species that used to share a row with others), or in a hand-added row.

Hand-added rows (no `taxon`: human haplotypes, spike-ins, sequences from field data) are kept as they were; a hand-added row that lies inside a generated row also names that row's species.

### Fine-grained names for single-species 12S rows (`code/Fine common names.R`)

The curated 12S names were mostly broad ("grouper" on 86 species, "wrasse" on 61, "mullet" on 43), while `common_name` is meant to be fine-grained. For every single-species row with a `curated` name that also names other species (in `common_name` or `common_name_broad`), the script looks up the species' English names on GBIF and picks one: the IUCN preferred name first, then the name most sources agree on, with a bonus for names that keep the family word ("sixbar grouper"). The name goes into `common_name`, the old one stays in `common_name_broad`, and `name_source` becomes `sourced from GBIF`.

It applies a name only at high or medium confidence (the GBIF match is exact, and IUCN prefers the name or two or more sources agree). It keeps the broad name at low confidence or when GBIF has no usable name, and leaves mammals, birds, reptiles and amphibians for a person, because a food or domestic name ("dog", "pork", "duck") may be intended. Rows of several species are not touched.

* **Second sources:** for each species left without a name, FishBase (fish only) and ITIS are looked up as well. The sheet gets `fishbase_name`, `itis_name`, their links, a `recommended_name` and a `recommended_basis` ("GBIF and FishBase agree", "FishBase only", and so on, plus a note when FishBase files the species under another scientific name). **These recommendations are never applied by the script**; copy the one you want into `your_decision`. GBIF takes some names from ITIS, so "GBIF and ITIS agree" can be the same record twice. Answers are saved in `data/inputs/fishbase-itis-names.csv`. Citations are under "Sources for the broad names" below.
* **Overruling it:** write a name in `your_decision` in `review/12S_fine_names_gbif.csv` and run the script again. The name goes onto that species' single-species rows as `curated`, and the species is not looked up again. **To keep a broad name, write the broad name there**; restoring it only in the main file would be overwritten on the next run.
* **Saved answers:** `data/inputs/gbif-vernacular-names.csv` holds what GBIF returned (first fetched 2026-12-04), so reruns give the same names and only new species need the network. Delete a species' lines to look it up again. Without a network the new species are left unchanged, with a warning.
* **First run (December 2026):** 868 rows were given a name, and 35 more (26 species) by decision on 2026-12-07 from the second sources. Names that cover more than one distinguishable unit (one-edit group, else exact group, else species) fell from 108 of 479 to about 25. These names are **not yet reviewed**: they follow GBIF, and a few are unusual (GBIF gives "plate fish" for *Bothus lunatus*, usually "peacock flounder").

### Names generated from the members

A row of several species (species that cannot be told apart with this amplicon) with no curated name gets one built from the members' common names (from the food list, else the `common_name` of the species' own single-species row), by the rule in `code/functions/compose_group_name.R`, the same rule that names the groups in `data/outputs/indistinguishable-groups/`: a shared name or last word where the members agree, otherwise their names listed ("shad, menhaden, herring, alewife, and american shad"), cut to six with "and other <taxon>" when there are more. `name_source` is `generated from members` for these rows, they are listed in `review/<marker>_generated_names.csv` with the rule that applied, and they are **re-derived on every run and never carried forward**, so they follow the species list and are not mistaken for curation. To replace one, write the name in `common_name` and set `name_source` to `curated`.

### Names follow the exact sequence, not the species groups

A name belongs to an amplicon: species that share a sequence share a row, or are combined by `assign_common_names()` when an ASV matches several rows. The wider groups in `data/outputs/indistinguishable-groups/` (linked through chains of shared sequences, or differing by one edit) do **not** set names, by choice (December 2026), so that species the amplicon can separate are not lumped; `common_name_broad` is for broader grouping. A name on a species with a one-edit neighbour is therefore less certain than one without: variation nobody has sequenced could cross that single base.

### Sources for the broad names under review (checked 2026-12-07)

The 147 rows flagged `fix` or `check` in `review/shorthand_review_2026-12-01.csv` had a recommended broad name chosen by judgement. All were accepted on 2026-12-07 (with "sea bass" for *Aporops bilinearis* and "sprat" for *Hyperlophus vittatus*) and are in `common_name_broad`; the decision is in `your_decision`. Each was checked against published names; the `cite_*` columns of that sheet give the source, the name as the source writes it, the URL, and whether it supports the broad name at species or at genus/family level. The other broad names in the file were not checked this way.

* Froese, R. and D. Pauly (Eds.). FishBase. World Wide Web electronic publication. https://www.fishbase.org (accessed 2026-12-07).
* Integrated Taxonomic Information System (ITIS). https://www.itis.gov, https://doi.org/10.5066/F7KH0KBK (retrieved 2026-12-07).
* U.S. Food and Drug Administration. The Seafood List, updated August 2026. https://www.hfpappexternal.fda.gov/scripts/fdcc/index.cfm?set=SeafoodList (accessed 2026-12-07). It lists very few of these species.

### Names that included the wrong taxa (2026-12-08)

These names claimed a food that the row's species do not include, or were misspelled. Both `common_name` and `common_name_broad` were changed, except where noted.

| Marker | Species in the row | Was | Now | Source |
|---|---|---|---|---|
| trnL | *Juglans* (9 rows) | pecans and walnuts | walnuts | ITIS TSN 503244 |
| trnL | *Carya* | pecans and walnuts | pecans and hickories | ITIS TSN 19234, 19242 |
| trnL | *Platostoma palustre* (3) | mint, oregano, thyme, rosemary, sage, and sesame | chinese mesona | Catalogue of Life (GBIF key 3881888) |
| trnL | *Mentha canadensis* | mint, oregano, thyme, rosemary, sage, and sesame | mint | VASCAN, GRIN (GBIF key 2927198) |
| trnL | *Amalocalyx microlobus; Asclepias syriaca* | sesame | milkweed | ITIS TSN 30310 (for *Asclepias*; *Amalocalyx* is not a milkweed) |
| trnL | squashes and gourds, no *Citrullus* | squashes, pumpkins, gourds, and watermelons | squashes, pumpkins, and gourds | the row's species list |
| trnL | lettuce group, no *Elaeis* | lettuce, chicory, safflower, and oil palm | lettuce, chicory, and safflower | the row's species list |
| trnL | *Olea, Osmanthus, Syringa* | olives and green beans | olives | the row's species list |
| trnL | *Cycas revoluta* (2) | sago | sago cycad | NParks Flora & Fauna Web, https://nparks.gov.sg/florafaunaweb/flora/5/1/5108 ("sago palm" is more common but also names *Metroxylon sagu*) |
| trnL | *Bixa orellana* | annato | annatto | ITIS TSN 22251 |
| trnL | *Oryza rufipogon* (rice reads are named at genus level; see the CHANGELOG paragraph on rice) | wild rice | rice | the 2026.12 CHANGELOG paragraph on rice. "wild rice" names *Zizania*; *O. rufipogon* is not told apart from cultivated rice by this trnL read (Londo et al. 2006, PNAS, https://doi.org/10.1073/pnas.0603152103, gives "asian wild rice" for the species) |
| 12S | *Minytrema melanops* (2; broad only) | carp | sucker | ITIS TSN 163959; FDA Seafood List common name |
| 12S | *Catostomus macrocheilus; Pantosteus columbianus* | carp | sucker | ITIS TSN 163896, 163897; FDA Seafood List common name |
| 12S | *Ptychocheilus oregonensis* (2; broad only) | carp | pikeminnow | ITIS TSN 163523; FDA Seafood List common name |
| 12S | *Pelecus cultratus; Scardinius erythrophthalmus* | carp | ziege and rudd | ITIS TSN 639627, 163613; FDA Seafood List common names |
| 12S | *Paranthias colonus; P. furcifer* (fine name only; broad stays "sea bass") | sea bass | creolefish | ITIS TSN 551113, 167838; FDA Seafood List common names |
| 12S | *Anas crecca crecca* (fine name only; broad stays "duck") | duck | Eurasian teal | GBIF vernacular names for this taxon (`data/inputs/gbif-vernacular-names.csv`). The same sequence is shared with mallard, so the read now reads "Eurasian teal and mallard" |

The FDA Seafood List gives "Carp" as the acceptable **market** name for these suckers, pikeminnows, ziege and rudd. We follow the species' common name instead, because they are not carps. `data/inputs/human-foods.csv` was changed to match (also *Ptychocheilus grandis*, "annatto" and "chinese mesona"), with a note on the fish entries.

### Further 12S name fixes (2026-12-08)

An automated screen found these names claiming a species or group that the row's species do not belong to. The rows and the reason for each are in `review/12S_names_to_check_2026-12-08.csv`. ITIS numbers are TSNs; "FDA" is the common name in the FDA Seafood List.

| Species in the row | `common_name` / `common_name_broad` was | Now | Source |
|---|---|---|---|
| *Hypomesus transpacificus* | delta smelt / surf smelt | delta smelt / smelt | ITIS 162032; FDA |
| *Delphinus capensis* | common dolphin and pantropical spotted dolphin | long-beaked common dolphin / dolphin | ITIS 555654 |
| *Pseudorca crassidens* | Irrawaddy dolphin and false killer whale | false killer whale / dolphin | ITIS 180463 |
| *Alopias superciliosus* | bigeye thresher and shortfin mako | bigeye thresher | ITIS 159921; FDA |
| *Opsanus beta* | gulf toadfish / oyster toadfish | gulf toadfish / toadfish | ITIS 164424; FDA |
| *Polyspina piosae* | crab | pufferfish | family Tetraodontidae (ITIS 646309 has no English name; GBIF lists "orange-barred pufferfish", not used) |
| *Abudefduf sordidus* (2 rows) | blackspot sergeant / surgeonfish | blackspot sergeant / damselfish | ITIS 170049; FDA |
| *Bubalus bubalis* | water buffalo and goat | water buffalo | ITIS 552476 |
| *Euthynnus alletteratus* | little tunny / kawakawa and skipjack tuna | little tunny / tuna | ITIS 172402 |
| *Euthynnus alletteratus; E. lineatus* | kawakawa and skipjack tuna | little tunny and black skipjack / tuna | ITIS 172402, 172405; FDA |
| *Gadus finnmarchicus; G. macrocephalus; G. ogac* | Alaska pollock, Pacific cod, Atlantic cod, and haddock | Alaska pollock and Pacific cod / cod and pollock | ITIS 164711, 164717; "Alaska pollock" kept from the earlier name (*G. finnmarchicus* is not in ITIS or FDA) |
| *Ctenopharyngodon idella* | grass carp and silver carp | grass carp | ITIS 163537; FDA |
| *Barbonymus schwanefeldii* | tinfoil barb / mud carp; bata | tinfoil barb / barb | the species' own name (not in ITIS or FDA) |
| *Perca fluviatilis; Sander canadensis* | European perch, sauger, and zander | European perch and sauger | ITIS 168470, 650171; FDA |
| *Lepomis gibbosus; L. microlophus* | sunfish; bluegill | pumpkinseed and redear sunfish / sunfish | ITIS 168144, 168154; FDA |
| *Lepomis gibbosus* | pumpkinseed / sunfish; bluegill | pumpkinseed / sunfish | ITIS 168144; FDA |
| *Pseudoplatystoma corruscans* | spotted sorubim / sorubi; caparari | spotted sorubim / catfish | FDA |
| *Pseudoplatystoma tigrinum* | tiger catfish / sorubi; caparari | tiger catfish / catfish | FDA (as "Tiger Sorubim") |
| *Oncorhynchus masou* and subspecies; *O. mykiss* | cutthroat trout, chum salmon, cherry salmon, and rainbow trout | cherry salmon and rainbow trout / salmon and trout | ITIS 161978, 161989; FDA |
| *Caprodon schlegelii* | sunrise perch / grouper | sunrise perch / sea bass | FDA ("Schlegel's Red Bass") |

## Review lists (`review/`)

| File | Contents |
|---|---|
| `<marker>_rows_needing_names.csv` | Rows still with no `common_name` (nearly all single-species rows), with a draft from the species' own common name when it has exactly one |
| `<marker>_rows_needing_common_name_broad.csv` | Rows with a `common_name` and no `common_name_broad`. Rewritten on every run. Empty for both markers as of 2026-12-07 |
| `12S_fine_names_gbif.csv` | Written by `code/Fine common names.R`: one line per species looked at, with the proposed name, confidence, status (applied / kept broad / not a fish), alternatives and, for species left without a name, the FishBase and ITIS names and a recommendation. Accumulates; `your_decision` is read back on the next run |
| `<marker>_generated_names.csv` | Rows whose name was generated from the members, with the rule that applied. Rewritten on every run |
| `<marker>_carried_names_species_changed.csv` | Rows that kept a curated name although their species list is no longer the one it was written for (species added or removed). **Check these first**: a name such as "yarrow, Indian chrysanthemum, and feverfew" may no longer cover a newly added chamomile |
| `<marker>_name_vs_group_flags.csv` | Named rows whose indistinguishable group (from `code/Indistinguishable groups.R`, which must run first) reaches species outside the row, so the name may claim too much for what the amplicon can tell apart. Gives the group, how many species lie outside the row, the first 15 of them, and the group's suggested name. **Flag only: a curated name is never replaced.** Uses the identical/substring groups, not the one-edit grouping, which touches almost every row. Rewritten on every run. Species with a primer-trimmed core under 25 bp are not in the groups table, so their rows are never flagged |
| `<marker>_retired_rows.csv` | Old curated rows nothing was carried from, with whether their species are still in the reference and still named |
| `summary.csv` | The numbers for each run (appended, with a `run` column) |

The two lists that compare with the previous file (`carried_names_species_changed`, `retired_rows`) and the two flags on `rows_needing_names` (`species_new_since_previous_file`, `carried_empty`) would be wiped by a second run, because by then the previous file is the one just written. So they accumulate: a re-run adds new entries and keeps the earlier ones. Delete an entry once it has been reviewed, or delete the file to start afresh.

## Result for v2026.12

| | trnL | 12S |
|---|---|---|
| Rows | 1,101 (was 1,037) | 2,421 (was 2,169; includes 23 hand-added rows) |
| Species / labels | 1,533 (276 not in the old file) | 2,024 (416 not in the old file) |
| Rows with a `common_name` | 666: 579 curated, 87 generated (was 565) | 2,051: 773 curated, 1,265 sourced from GBIF, 13 generated, 23 hand-added (was 1,701 curated) |
| Rows without | 435 (was 472) | 370 (was 468) |
| Old curated rows retired | 5 (3 whose species left the reference) | 259 (147 whose species left the reference; the rest merged into one row) |

The test that matters is what `assign_common_names()` does. Giving it one ASV per distinct primer-trimmed reference sequence (with its species in the `Species` column so sibling propagation works), the share of ASVs that get a name is:

| | old file | new file |
|---|---|---|
| trnL | 50.0% (503 of 1,005) | 58.9% (592) |
| 12S | 65.3% (1,498 of 2,293) | 66.4% (1,522) |

The rebuild keeps every earlier name and adds the 276 + 416 new species to the files. Naming the multi-species rows from their members is what lifts trnL by eight points (87 rows). What is still empty is almost entirely single-species rows: 433 of the 435 trnL rows and 778 of the 782 12S rows. 404 trnL and 182 12S rows have exactly one food-list common name, which `review/*_rows_needing_names.csv` offers as a draft; 31 trnL and 600 12S rows have no common name for any of their species in the food list. Turning single-name drafts into `common_name` values is a curation decision (the food-list name is not always the display name), so it is not done automatically.

**After the rebuild (2026-12-11).** The single-name drafts above were reviewed and added as `curated` rows (554 rows: 155 12S and 399 trnL, with `common_name_broad` set to the same name), together with 33 rows for 13 species named by hand and 4 rows of 12S that were also named by hand. Rows without a `common_name` are now 183 of 2,406 (12S) and 29 of 1,101 (trnL; two of them several-species rows). The table above is the output of the rebuild and was not updated. On 2026-12-18 the 88 human haplotypes in the 12SV5 reference were reverse-complemented to the same strand as every other record (see the CHANGELOG). That made 15 hand-added human rows duplicates of reference rows, so a re-run dropped them and the file went from 2,421 to 2,406 rows; no species lost its name. Rows left empty were given their scientific name as a placeholder (2026-12-18), in both name columns and marked `scientific name placeholder` in `name_source`: 183 12S rows and 29 trnL rows. They stay on `rows_needing_names`, and a name curated in a later release replaces the placeholder. The counts above are of rows that had no name before the placeholder. The review lists were regenerated on 2026-12-14, so `rows_needing_names` now holds only the rows still empty.

For the species that share an amplicon, `data/outputs/indistinguishable-groups/species_groups_v2026.12.csv` has `group_common_name`, made by the same rule.
