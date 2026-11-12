collapse_to_group_rank <- function(taxtab, map, level_col = "lowest_level",
                                   scheme = c("exact", "one_edit"), new_col = "collapsed_level") {
  ### Agglomerating 12S results when some species cannot be told apart.
  ###
  ### `taxtab` is a taxonomy table (a data frame, matrix or phyloseq tax_table)
  ### with one row per ASV. `level_col` holds the most specific name each ASV was
  ### assigned (the `lowest_level` column used on the handbook's glomming page).
  ### `map` is `data/outputs/indistinguishable-groups/12SV5_rank_collapse_map_<release>.csv`.
  ###
  ### For every ASV whose `level_col` is a species in `map`, the new column holds the
  ### name that species collapses to: the species itself when nothing in the
  ### reference shares its V5 amplicon, otherwise the lowest taxon shared by the
  ### whole group of species that cannot be separated (genus, family, ...).
  ### ASVs already assigned above species, or to a name not in `map`, keep their
  ### value.
  ###
  ### The new column is put FIRST in the table. phyloseq::tax_glom() only merges
  ### ASVs whose values match in every column up to and including `taxrank`, so a
  ### collapsed column placed after the other ranks would merge nothing.
  ### glom_to_group_rank() below does the whole job on a phyloseq object:
  ###     ps <- glom_to_group_rank(ps, map)
  ###
  ### scheme "exact" groups species whose amplicons are identical or contained in
  ### one another. "one_edit" also groups species whose amplicons differ by one base
  ### or less, the more cautious choice because one base is within sequencing error.
  scheme <- match.arg(scheme)
  stopifnot(is.data.frame(map), "species" %in% names(map))
  col <- if (scheme == "exact") "collapse_taxon" else "collapse_taxon_1edit"
  stopifnot(col %in% names(map), !anyDuplicated(map$species))
  tx  <- as.data.frame(as.matrix(taxtab), stringsAsFactors = FALSE)
  if (!level_col %in% names(tx)) stop("`", level_col, "` is not a column of the taxonomy table")
  lvl <- as.character(tx[[level_col]])
  new <- unname(setNames(map[[col]], map$species)[lvl])
  tx[[new_col]] <- NULL
  tx <- cbind(setNames(data.frame(ifelse(is.na(new) | !nzchar(new), lvl, new), stringsAsFactors = FALSE), new_col), tx)
  rownames(tx) <- rownames(as.matrix(taxtab))
  tx
}

glom_to_group_rank <- function(ps, map, level_col = "lowest_level",
                               scheme = c("exact", "one_edit"), new_col = "collapsed_level") {
  ### Collapse and merge in one call: adds the collapsed column, runs
  ### phyloseq::tax_glom() on it (read counts of merged ASVs are summed, and the
  ### most abundant ASV's taxonomy represents the group), then sets `level_col` to the
  ### collapsed name so later steps that read `lowest_level` see the merged taxon.
  ### NArm = FALSE, so ASVs without a name are kept, not dropped.
  ### Columns for ranks below the collapse rank (species, genus, ...) describe the
  ### most abundant member and should not be read for merged groups.
  if (!requireNamespace("phyloseq", quietly = TRUE)) stop("glom_to_group_rank() needs the phyloseq package")
  scheme <- match.arg(scheme)
  tx <- collapse_to_group_rank(phyloseq::tax_table(ps), map, level_col, scheme, new_col)
  phyloseq::tax_table(ps) <- phyloseq::tax_table(as.matrix(tx))
  ps <- phyloseq::tax_glom(ps, taxrank = new_col, NArm = FALSE)
  tt <- as.data.frame(as.matrix(phyloseq::tax_table(ps)), stringsAsFactors = FALSE)
  tt[[level_col]] <- tt[[new_col]]
  phyloseq::tax_table(ps) <- phyloseq::tax_table(as.matrix(tt))
  ps
}
