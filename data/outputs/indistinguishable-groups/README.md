# Species the amplicons cannot tell apart

Which species in a reference release share an amplicon, so that a read matching one cannot be assigned to just that species. Made by [`code/Indistinguishable groups.R`](../../../code/Indistinguishable%20groups.R) from the release named in the file suffix, and **specific to that release**: run it again after any change to the reference (group IDs are not stable across releases).

```bash
Rscript "code/Indistinguishable groups.R" . _v2026.12
```

## How groups are defined

Amplicons are compared **after trimming the primer sites** (g/h and 12SV5), because denoised ASVs have their primers removed. trnL c/d is already primer-trimmed. Two species are linked when

1. a sequence is **identical** in both, or
2. a sequence of one is a **substring** of a longer sequence of the other (the trnL harmonization workflow matches ASVs by substring), or, as a second and more cautious grouping for g/h and 12SV5 only,
3. their sequences differ by **one edit or less** (one base is within sequencing error).

A group is a connected set of linked species, so every species is in at most one group and a group can be collapsed to one name consistently. Records without a binomial species name, or with an amplicon shorter than 25 bp after trimming, are not analysed.

## Files

| File | One row per | Use |
|---|---|---|
| `species_groups_<release>.csv` | species per marker | Status of each species, its group, what it collapses to, and a group common name |
| `groups_<release>.csv` | group of 2 or more species | The members, the lowest rank they all share, and a suggested common name |
| `12SV5_rank_collapse_map_<release>.csv` | 12SV5 species | The lookup for agglomerating 12S results (below) |

Release v2026.12:

| Marker | Species analysed | In a group (identical or substring) | Groups | Never distinguishable | In a group, allowing 1 edit |
|---|---|---|---|---|---|
| trnL g/h | 1,250 | 889 (71%) | 176 | 713 | 1,014 (81%) |
| trnL c/d | 1,172 | 421 (36%) | 125 | 101 | not computed |
| 12SV5 | 1,983 | 460 (23%) | 157 | 396 | 911 (46%) |

"Never distinguishable" means every sequence the species has is shared with another species. "Partly shared" means it has some sequence of its own and some shared ones.

## Agglomerating 12S results

`tax_glom(taxrank = "lowest_level")` treats each species name as a separate taxon, but the 12SV5 classifier names one species even when several have the same V5 amplicon, so identical reads can end up split between species. The map says what each species should be collapsed to: itself when nothing shares its amplicon, otherwise the lowest taxon shared by its whole group (genus, family, ...).

```r
source("code/functions/collapse_to_group_rank.R")
map  <- read.csv("data/outputs/indistinguishable-groups/12SV5_rank_collapse_map_v2026.12.csv")
# glom_to_group_rank() merges on a `lowest_level` column (the most specific rank of
# each ASV), which the taxonomy assignment does not make. Without it the call stops.
tt <- as.data.frame(as(phyloseq::tax_table(ps12), "matrix"))
tt$lowest_level <- dplyr::coalesce(tt$species, tt$genus, tt$family, tt$order, tt$class, tt$phylum, tt$kingdom)
phyloseq::tax_table(ps12) <- phyloseq::tax_table(as.matrix(tt))
ps12 <- glom_to_group_rank(ps12, map)                      # identical / substring groups
# Or, instead of the line above (not after it), the cautious grouping that also merges 1-edit neighbours:
# ps12 <- glom_to_group_rank(ps12, map, scheme = "one_edit")
```

The column names are those of `foodseq.tools::assignment_12S()`; `species` holds the full binomial. Build the column from the ranks, not from the `taxa` column of `assign_common_names()`, which is empty for ASVs that match no name row (`tax_glom()` would merge all of those into one).

`collapse_to_group_rank()` only adds the column; `glom_to_group_rank()` also runs `tax_glom()` and keeps `lowest_level` in step. The new column is placed first because `tax_glom()` merges only ASVs that match in every column up to the one chosen. Read counts are summed, and the columns for ranks below the collapse rank describe the most abundant member, so don't read them for merged groups. ASVs assigned above species, or to a name not in the map, are left as they are.

**Map columns:** `species`, `genus`, `family`, `collapse_rank`, `collapse_taxon`, `group_id`, `n_species_in_group`, the same four with `_1edit` for the cautious grouping, `group_common_name` and `review_flag`.

**Read `review_flag`.** A group that shares a rank above family (class or order) usually means a mislabelled record in the reference rather than real ambiguity. In v2026.12 one 12SV5 group is flagged: *Coris aygula* with three *Lutjanus* species. It was reviewed and is genuine (the whole 12S genes of *C. aygula* and *L. kasmira* differ by about 7%; only the short V5 window is shared), so the V5 amplicon really cannot separate them and the collapse rank is the class Actinopteri. That is correct but coarse; for these species you may prefer to leave them uncollapsed. The five mislabelled groups found in the same review were fixed by omitting the records (see `data/inputs/omit-accessions.csv`). Check the flag again after any new release, since a flagged group is usually a reference problem.

## Common names

`group_common_name` in `species_groups_<release>.csv` (`suggested_common_name` in `groups_<release>.csv`) names the set of species an ASV could be. The rule is in `code/functions/compose_group_name.R`, which `code/Common names.R` also uses for the common-name files, so the same species get the same name in both. A species that shares its amplicon with none keeps its own common name. For a group:

* no member has a common name: a taxon label such as "Rosaceae (family)";
* all named members give one name: that name ("sardine");
* at least 90% of the named members end in the same word: that word ("tuna");
* otherwise the members' common names, listed with the most species first (ties: the shorter, more general name, then alphabetical), for example "shad, menhaden, herring, alewife, and american shad" for the Clupeidae group of *Alosa* and *Brevoortia*. More than six names are cut to six and end "and other <taxon>" ("plum, sloe, peach, almond, apricot, peach plum, and other *Prunus*").

`common_name_basis` (in `groups_<release>.csv`) says which rule applied. Of the 458 identical-or-substring groups across the three markers, 261 are composed from the members' names, 87 share a last word, 83 share one name, 16 have a single named member and 11 fall back to a taxon label. The names come from the food list, so species without a common name are not mentioned and a list can under-describe the group; they are generated, not curated.

```r
sp  <- read.csv("data/outputs/indistinguishable-groups/species_groups_v2026.12.csv")
sp  <- sp[sp$marker == "12SV5", ]
group_name <- setNames(sp$group_common_name, sp$species)   # species -> name for its group
```

## Limits

* It reflects only what the reference contains. A species with one record may carry variation nobody has sequenced, and a species missing from the reference is not in any group.
* A mislabelled record can create a false group, or hide a real difference. Records from nuclear chromosomes (copies of plastid DNA) do the same: two such rice records were removed from g/h in v2026.12 because they made *Oryza sativa* look distinguishable from *O. glaberrima*, and six other nuclear records (*Brassica*, tomato) remain unreviewed.
* ASVs shorter than the reference amplicon are more ambiguous than shown.
* c/d is not checked for one-edit neighbours (it is slow at that length).
