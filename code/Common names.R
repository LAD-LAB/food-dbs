## Rebuild the common-name files from a reference release.
##
##   Rscript "code/Common names.R" . _v2026.12            # write the files
##   Rscript "code/Common names.R" . _v2026.12 --dry      # measure only, write nothing
##   Rscript "code/Common names.R" . _v2026.12_ext --marker=12S   # one marker only (what Extend uses)
##   Rscript "code/Common names.R" . -                    # the date-less files the pipeline writes
##
## Called automatically at the end of foodseq_reference_pipeline.Rmd and Extend reference.Rmd, before the
## QC gate, whose check 12 reports whether the files cover every amplicon in the reference.
##
## What it writes to data/outputs/common-names/:
##   "trnL common names.csv", "12S common names.csv"
##       One row per DISTINCT reference amplicon, in the layout assign_common_names() reads:
##       asv, name, taxon, common_name, common_name_broad, family (+ taxa_number, Notes, genus,
##       genus_common_name for trnL). asv/name/taxon/taxa_number are rebuilt
##       from the reference; the hand-curated columns are CARRIED from the previous file, never
##       regenerated (see "Carrying curation" below).
##       common_name = the fine-grained name (one species, or the species an amplicon cannot tell apart);
##       common_name_broad = the broad name for plotting (several fine names may share one).
##       Columns were renamed in 2026-12: conventional_name -> common_name, common_name -> all_common_names,
##       general_name -> common_name_broad, genus_conventional_name -> genus_common_name. all_common_names was then
##       removed from the files: it is now only a column of two review lists. A previous file in the
##       old layout is read through that mapping (a file with no general_name is read as if the broad name
##       were the old conventional_name).
##   review/<marker>_rows_needing_common_name_broad.csv   rows that have a common_name and no common_name_broad
##   review/<marker>_rows_needing_names.csv   rows with no common_name, with a draft
##   review/<marker>_retired_rows.csv         previously curated rows that no new row was carried from
##   review/<marker>_carried_names_species_changed.csv   carried names whose species list is no longer the one they were written for
##       (these two accumulate across runs, because each run's 'previous file' is the last run's output)
##   review/<marker>_name_vs_group_flags.csv   named rows whose indistinguishable group (species_groups<suffix>.csv from
##       code/Indistinguishable groups.R, run first) reaches species outside the row, so the name may claim too much. Flag only.
##   review/summary.csv                       the numbers
##
## Carrying curation, in order, per new row:
##   1. the previous row with the identical amplicon             -> all curated columns
##      (else an old row whose amplicon contains / is contained in this one, if they all agree)
##   2. a previous row with the identical species list           -> all curated columns
##   3. every species has a single-species previous row and they
##      agree on one common_name                                 -> that name
##   otherwise common_name is left empty and the row is listed for review.
##   An empty row is then given its scientific name in both name columns, name_source "scientific name placeholder" (it stays on the
##   review list, and is re-derived on every run, so a real name replaces it as soon as one is curated).
## assign_common_names() reads common_name (and genus_common_name), so an empty one means "no name". NOTE: the
## copies of assign_common_names() released before the 2026-12 rename read `conventional_name`; they need the
## updated function to read these files.
##
## The previous files are read from the working tree; run this BEFORE committing new ones, or the
## carry source is the file you just wrote (re-running is harmless: step 1 then matches every row).

suppressMessages({ library(Biostrings); library(readr); library(dplyr) })
args <- commandArgs(trailingOnly = TRUE)
REPO <- if (length(args) >= 1) args[1] else "."
SFX  <- if (length(args) >= 2 && !startsWith(args[2], "--")) args[2] else "_v2026.12"
if (SFX %in% c("-", "")) SFX <- ""                    # "-" = the date-less files, as in the QC gate
ONLY <- sub("^--marker=", "", args[grepl("^--marker=", args)])
ONLY <- if (length(ONLY)) trimws(strsplit(ONLY, ",")[[1]]) else c("trnL", "12S")
stopifnot(all(ONLY %in% c("trnL", "12S")))
DRY  <- "--dry" %in% args
setwd(REPO)
source(file.path("code", "functions", "compose_group_name.R"))

OUT  <- file.path("data", "outputs", "common-names")
REV  <- file.path(OUT, "review")
cfg <- list(
  trnL = list(dir = "trnL",  seq = "trnLGH%s.fasta", tax = "trnLGH_taxonomy%s.fasta", file = "trnL common names.csv", tag = "trnL", trim = c(17, 22)),
  `12S` = list(dir = "12Sv5", seq = "12Sv5%s.fasta",  tax = "12Sv5_taxonomy%s.fasta",  file = "12S common names.csv",  tag = "12S", trim = c(18, 18)))

## Common names from the food list (human-foods.csv, whose own column is `common_name`): scientific_name or build_name -> name
foods <- read_csv(file.path("data", "inputs", "human-foods.csv"), show_col_types = FALSE, na = c("", "NA"))
fl <- bind_rows(transmute(foods, label = scientific_name, cn = common_name),
                transmute(foods, label = build_name,      cn = common_name)) |>
  filter(!is.na(label), !is.na(cn)) |> distinct(label, .keep_all = TRUE)
food_cn <- setNames(fl$cn, fl$label)

lca_name <- function(lin) {                      # lin: list of rank vectors (trnL 10 fields, 12S 8)
  n <- length(lin[[1]]); keep <- character(0); last <- NA_character_
  for (j in seq_len(n)) {
    v <- vapply(lin, `[`, "", j)
    if (length(unique(v)) == 1 && v[1] != "NA") last <- v[1] else break
  }
  last
}
split_list <- function(x) strsplit(x, "; ", fixed = TRUE)

read_old <- function(path) {
  x <- read_csv(path, show_col_types = FALSE, na = character(), col_types = cols(.default = col_character()),
                locale = locale(encoding = "UTF-8"))
  names(x)[1] <- "row"
  # A previous file in an older layout: the fine name was `conventional_name`, the machine list of every
  # taxon's name was `common_name`, and there was no broad name (so every name in it was already the broad
  # one) until `general_name` was added. Map them onto the current columns.
  if ("conventional_name" %in% names(x)) {
    if (!("general_name" %in% names(x))) x$general_name <- x$conventional_name
    ren <- c(common_name = "all_common_names", conventional_name = "common_name", general_name = "common_name_broad",
             genus_conventional_name = "genus_common_name")
    hit <- names(x) %in% names(ren); names(x)[hit] <- unname(ren[names(x)[hit]])
  }
  if (!("name_source" %in% names(x))) x$name_source <- ifelse(x$common_name != "", "curated", "")
  # re-derived below, never carried: group names, and the scientific-name placeholders given to unnamed rows
  rederive <- x$name_source %in% c("generated from members", "scientific name placeholder")
  x$common_name[rederive] <- ""
  x$common_name_broad[rederive] <- ""
  x
}

summary_rows <- list()
for (m in names(cfg)) {
  if (!(m %in% ONLY)) next
  k <- cfg[[m]]; d <- file.path("data", "outputs", "dada2-compatible", k$dir)
  if (!file.exists(file.path(d, sprintf(k$seq, SFX)))) { cat(sprintf("%s: no reference file for suffix '%s' - skipped\n", m, SFX)); next }
  a <- readDNAStringSet(file.path(d, sprintf(k$seq, SFX))); t <- readDNAStringSet(file.path(d, sprintf(k$tax, SFX)))
  stopifnot(length(a) == length(t), identical(unname(as.character(a)), unname(as.character(t))))
  recs <- tibble(acc = sub("\\s.*$", "", names(a)), label = sub("^\\S+\\s+", "", names(a)),
                 lineage = names(t), seq = unname(as.character(a)))
  lin <- strsplit(sub("^>", "", recs$lineage), ";", fixed = TRUE)

  old_path <- file.path(OUT, k$file); old <- read_old(old_path)
  cur_cols <- intersect(c("common_name", "common_name_broad", "family", "Notes", "genus", "genus_common_name"), names(old))
  old_sp <- split_list(old$taxon)

  ## one row per distinct amplicon
  idx <- split(seq_len(nrow(recs)), recs$seq)
  rows <- lapply(names(idx), function(s) {
    i <- idx[[s]]; labs <- sort(unique(recs$label[i]), method = "radix")
    tibble(asv = s, name = lca_name(lin[i]), taxon = paste(labs, collapse = "; "), n_taxa = length(labs))
  }) |> bind_rows() |> arrange(asv)
  rows$core <- substr(rows$asv, k$trim[1] + 1, nchar(rows$asv) - k$trim[2])   # primer sites removed, as in a denoised ASV

  ## all_common_names, the name of every species in a row (shown in the review lists, and the members' names
  ## that group names are built from): food list, then the common_name of the species' own single-species row
  ## in the previous file (covers non-food species such as the mouse)
  old_single <- old[lengths(old_sp) == 1 & old$common_name != "", ]
  old_cn <- setNames(old_single$common_name, old_single$taxon)
  lookup_cn <- function(lab) { v <- unname(food_cn[lab]); miss <- is.na(v); v[miss] <- unname(old_cn[lab[miss]]); v[is.na(v)] <- "NA"; v }
  rows$all_common_names <- vapply(split_list(rows$taxon), function(l) paste(lookup_cn(l), collapse = "; "), "")

  ## carry curation
  ## Hand-added rows have no taxon (human haplotypes, the spike-ins, field sequences that were never in a
  ## reference). They are not regenerated and not dropped: a manual row whose sequence now lies inside a
  ## generated row gives that row's species its name; the rest are appended unchanged.
  manual_i <- which(old$taxon == "")
  # assign_common_names() finds an ASV by asking whether it is a substring of the file's asv, and the ASV has no
  # primer sites; so an old asv 'covers' a new row when it contains the row's core, or lies inside the row's amplicon.
  covers <- function(oa, r) grepl(rows$core[r], oa, fixed = TRUE) || grepl(oa, rows$asv[r], fixed = TRUE)
  man_sp <- character(0); man_covered <- rep(FALSE, length(manual_i))
  for (q in seq_along(manual_i)) {
    oa <- old$asv[manual_i[q]]; if (old$common_name[manual_i[q]] == "") next
    hit <- which(vapply(seq_len(nrow(rows)), function(r) covers(oa, r), TRUE))
    if (length(hit)) { man_covered[q] <- TRUE
      for (h in hit) { l <- split_list(rows$taxon[h])[[1]]; if (length(l) == 1 && is.na(man_sp[l])) man_sp[l] <- old$common_name[manual_i[q]] } }
  }
  ## label -> every common_name it carries in any old row, and the first such row
  has_nm <- old$common_name != "" & old$taxon != ""
  ol <- tibble(label = unlist(old_sp[has_nm]), cn = rep(old$common_name[has_nm], lengths(old_sp[has_nm])), src = rep(which(has_nm), lengths(old_sp[has_nm])))
  lab_names <- split(ol$cn, ol$label); lab_src <- split(ol$src, ol$label)
  m1 <- match(rows$asv, old$asv)
  m2 <- match(rows$taxon, old$taxon)
  carry <- matrix("", nrow(rows), length(cur_cols), dimnames = list(NULL, cur_cols)); basis <- rep("none", nrow(rows))
  src_row <- rep(NA_integer_, nrow(rows))
  for (r in seq_len(nrow(rows))) {
    src <- if (!is.na(m1[r])) { basis[r] <- "identical amplicon"; m1[r] } else if (!is.na(m2[r])) { basis[r] <- "identical species list"; m2[r] } else NA
    if (is.na(src)) {
      # The old files were built from an older reference whose amplicons were cut a few bases
      # differently at the primer ends, so a sequence that is the same record can fail an exact
      # match. assign_common_names() matches by containment, so do the same: old rows whose
      # amplicon contains this one, or is contained in it. Accept only if they agree.
      ov <- which(vapply(old$asv, function(o) covers(o, r), TRUE) & old$taxon != "")
      nmv <- unique(old$common_name[ov]); nmv <- nmv[nmv != ""]
      if (length(ov) > 0 && length(unique(old$common_name[ov])) == 1 && length(nmv) == 1) { src <- ov[1]; basis[r] <- "overlapping old amplicon" }
    }
    if (!is.na(src)) { carry[r, ] <- unlist(old[src, cur_cols]); src_row[r] <- src; next }
    # Species-level: every label already carries one agreed name somewhere in the old file
    # (a subspecies label, or a species that used to share a row with others).
    labs <- split_list(rows$taxon[r])[[1]]
    cand <- lapply(labs, function(l) unique(c(lab_names[[l]], unname(man_sp[l]))[!is.na(c(lab_names[[l]], unname(man_sp[l])))]))
    if (all(lengths(cand) == 1) && length(unique(unlist(cand))) == 1) {
      carry[r, "common_name"] <- cand[[1]]
      if (!is.null(lab_src[[labs[1]]]) && any(cand[[1]] == old$common_name[lab_src[[labs[1]]]])) {
        src_row[r] <- lab_src[[labs[1]]][old$common_name[lab_src[[labs[1]]]] == cand[[1]]][1]; basis[r] <- "species name from an old row"
      } else basis[r] <- "species name from a manual row"
      # the broad name travels with the fine one; with no source row (a manual row) the two are the same name
      carry[r, "common_name_broad"] <- if (!is.na(src_row[r])) old$common_name_broad[src_row[r]] else carry[r, "common_name"]
    }
  }
  ## Rows with several species and no curated name: build one from the members' common names (the same
  ## rule as group_common_name in code/Indistinguishable groups.R). Re-derived on every run, so it follows
  ## the species list; marked in name_source so it is never mistaken for curation.
  ## Provenance travels with a carried name: it keeps the label of the old row it came from (for example
  ## "sourced from GBIF"). Only "generated from members" is re-derived (above), and a name whose source row has
  ## no label, or no source row, is hand-curated.
  src_label <- rep("", nrow(rows)); has_src <- !is.na(src_row); src_label[has_src] <- old$name_source[src_row[has_src]]
  name_src <- ifelse(carry[, "common_name"] != "", ifelse(src_label %in% c("", "generated from members"), "curated", src_label), "")
  gen_basis <- rep(NA_character_, nrow(rows))
  for (r in which(carry[, "common_name"] == "" & rows$n_taxa > 1)) {
    labs <- split_list(rows$taxon[r])[[1]]; nmv <- lookup_cn(labs); nmv[nmv == "NA"] <- NA
    if (all(is.na(nmv))) next
    g <- compose_group_name(nmv, rows$name[r]); carry[r, "common_name"] <- g[["name"]]; carry[r, "common_name_broad"] <- g[["name"]]   # a group the amplicon cannot split is its own broad name
    name_src[r] <- "generated from members"; gen_basis[r] <- g[["basis"]]
  }
  res <- bind_cols(rows[c("asv", "name", "taxon")], as_tibble(carry)); res$name_source <- name_src
  if (m == "trnL") res$taxa_number <- as.character(rows$n_taxa)
  col_order <- c("asv", "name", "taxon", "common_name", "common_name_broad", "family", if (m == "trnL") c("taxa_number", "Notes", "genus", "genus_common_name"), "name_source")
  res <- res[, col_order]
  man_keep <- manual_i[!man_covered]                       # manual rows no generated row contains: keep as they were
  if (length(man_keep)) res <- bind_rows(res, mutate(old[man_keep, col_order], across(everything(), as.character)))
  res <- bind_cols(row = as.character(seq_len(nrow(res))), res)

  ## review lists
  gen <- seq_len(nrow(rows)); unnamed <- res$common_name == ""; unnamed[setdiff(seq_len(nrow(res)), gen)] <- FALSE
  new_sp  <- setdiff(unlist(split_list(rows$taxon)), unlist(old_sp))
  draft <- vapply(seq_len(nrow(res)), function(r) { if (r > nrow(rows)) return(""); labs <- split_list(rows$taxon[r])[[1]]
    cn <- unname(lookup_cn(labs)); cn <- unique(cn[cn != "NA"]); if (length(cn) == 1) cn else "" }, "")
  review <- res[unnamed, c("row", "name", "taxon")] |>
    mutate(all_common_names = rows$all_common_names[which(unnamed)], draft_common_name = draft[unnamed], species_new_since_previous_file = vapply(split_list(taxon), function(l) all(l %in% new_sp), TRUE),
           carried_empty = basis[unnamed] != "none", asv = res$asv[unnamed])
  idx_gen <- which(!is.na(gen_basis))
  generated <- tibble(row = res$row[idx_gen], name = res$name[idx_gen], taxon = res$taxon[idx_gen], common_name = res$common_name[idx_gen], basis = gen_basis[idx_gen])
  ## common_name_broad is the broad name for plotting; common_name is the fine one. A row that has the fine name
  ## and no broad one is listed, so it is never left blank by accident (assign_common_names() would give it no broad name).
  nb <- which(res$common_name != "" & res$common_name_broad == "")
  needs_broad <- tibble(res[nb, c("row", "name", "taxon")], all_common_names = rows$all_common_names[nb], res[nb, c("common_name", "family", "name_source")])
  ## Indistinguishable groups (code/Indistinguishable groups.R, which runs first): species the amplicon cannot
  ## tell apart. A row's name can only be right for the species in the row, so every named row whose group
  ## reaches species outside it is listed. FLAG ONLY: a curated name is never replaced by a group name.
  ## Unnamed rows get the group's suggested name as a second draft on the rows-needing-names list.
  group_flags <- NULL
  gfile <- file.path("data", "outputs", "indistinguishable-groups", sprintf("species_groups%s.csv", SFX))
  if (!file.exists(gfile)) {
    cat(sprintf("%s: %s not found - run code/Indistinguishable groups.R first; no group flags written\n", m, gfile))
  } else {
    gt <- read_csv(gfile, show_col_types = FALSE, na = character(), col_types = cols(.default = col_character()), locale = locale(encoding = "UTF-8"))
    gt <- gt[gt$marker == (if (m == "trnL") "trnL g/h" else "12SV5") & gt$group_id != "NA" & gt$group_id != "", ]   # species alone in their group have "NA"
    gid <- setNames(gt$group_id, gt$species); members <- split(gt$species, gt$group_id)
    gname <- setNames(gt$group_common_name[match(names(members), gt$group_id)], names(members))
    sp_key <- function(l) ifelse(l %in% gt$species, l, sub("^(\\S+ \\S+).*$", "\\1", l))   # subspecies and varieties belong to their species
    flag_rows <- lapply(seq_len(nrow(rows)), function(r) {
      kk <- unique(sp_key(split_list(rows$taxon[r])[[1]])); g <- unique(unname(gid[kk[kk %in% names(gid)]]))
      if (!length(g)) return(NULL)
      mem <- unique(unlist(members[g])); outside <- setdiff(mem, kk)
      if (!length(outside)) return(NULL)
      tibble(row = res$row[r], name = res$name[r], common_name = res$common_name[r], name_source = res$name_source[r], taxon = rows$taxon[r],
             group_id = paste(g, collapse = "; "), n_species_in_group = length(mem), n_species_outside_row = length(outside),
             species_outside_row = paste(head(sort(outside), 15), collapse = "; "), group_suggested_name = paste(unique(gname[g]), collapse = " | "))
    })
    group_flags <- bind_rows(Filter(Negate(is.null), flag_rows))
    if (!nrow(group_flags)) group_flags <- tibble(row = character(), name = character(), common_name = character(), name_source = character(), taxon = character(),
      group_id = character(), n_species_in_group = integer(), n_species_outside_row = integer(), species_outside_row = character(), group_suggested_name = character())
    mm <- match(review$row, group_flags$row)
    review$n_species_outside_row <- ifelse(is.na(mm), 0L, group_flags$n_species_outside_row[mm])
    review$group_suggested_name <- ifelse(is.na(mm), "", group_flags$group_suggested_name[mm])
    group_flags <- group_flags[group_flags$common_name != "", ]
    cat(sprintf("%s: %d named rows whose indistinguishable group reaches species outside the row (review/%s_name_vs_group_flags.csv)\n", m, nrow(group_flags), k$tag))
  }
  # Rows whose curated name was carried but whose species list is not the one it was written for.
  chg <- which(!is.na(src_row) & rows$taxon != old$taxon[src_row] & carry[, "common_name"] != "")
  changed <- tibble(row = res$row[chg], name = res$name[chg], common_name = carry[chg, "common_name"], basis = basis[chg],
                    taxon_now = rows$taxon[chg], taxon_when_named = old$taxon[src_row[chg]],
                    species_added = vapply(chg, function(r) paste(setdiff(split_list(rows$taxon[r])[[1]], split_list(old$taxon[src_row[r]])[[1]]), collapse = "; "), ""),
                    species_removed = vapply(chg, function(r) paste(setdiff(split_list(old$taxon[src_row[r]])[[1]], split_list(rows$taxon[r])[[1]]), collapse = "; "), ""))
  retired <- old[!(seq_len(nrow(old)) %in% c(src_row, manual_i)) & old$common_name != "", c("row", "asv", "name", "taxon", "common_name")]
  named_now <- unique(unlist(split_list(rows$taxon[!unnamed[gen]])))
  retired$species_in_reference <- vapply(split_list(retired$taxon), function(l) all(l %in% unlist(split_list(rows$taxon))), TRUE)
  retired$species_named_now <- vapply(split_list(retired$taxon), function(l) all(l %in% named_now), TRUE)

  sp_all <- unique(unlist(split_list(rows$taxon))); sp_unnamed <- unique(unlist(split_list(rows$taxon[unnamed[gen]])))
  sp_named <- unique(unlist(split_list(rows$taxon[!unnamed[gen]])))
  old_unn <- old$common_name == ""
  s <- tibble(marker = m, reference = SFX, rows = nrow(res), species = length(sp_all),
              rows_from_identical_amplicon = sum(basis == "identical amplicon"), rows_from_identical_species_list = sum(basis == "identical species list"),
              rows_from_overlapping_amplicon = sum(basis == "overlapping old amplicon"), rows_from_species_level_name = sum(basis %in% c("species name from an old row", "species name from a manual row")), manual_rows_absorbed = sum(man_covered), manual_rows_kept = length(man_keep), rows_carried_with_changed_species_list = nrow(changed),
              rows_generated_from_members = sum(name_src == "generated from members"), rows_with_common_name = sum(!unnamed[gen]) , rows_without = sum(unnamed), rows_with_common_name_but_no_common_name_broad = nrow(needs_broad),
              species_only_in_unnamed_rows = length(setdiff(sp_unnamed, sp_named)), species_new_since_previous_file = length(new_sp),
              old_rows = nrow(old), old_rows_without_name = sum(old_unn), old_rows_retired_with_a_name = nrow(retired),
              retired_and_species_no_longer_named = sum(!retired$species_named_now), retired_and_species_gone_from_reference = sum(!retired$species_in_reference))
  summary_rows[[m]] <- s; print(as.data.frame(t(s)), right = FALSE)

  ## Rows still without a name after everything above get their scientific name as a placeholder, so that a
  ## filter on common_name (e.g. !is.na) keeps them in plots. Marked in name_source, and listed in the review
  ## lists above (which were built before this step), so a real name replaces it in a later release. Hand-added
  ## rows (no taxon) are left as they were.
  ph <- which(res$common_name == "" & seq_len(nrow(res)) <= nrow(rows))
  if (length(ph)) { res$common_name[ph] <- res$name[ph]; res$common_name_broad[ph] <- res$name[ph]; res$name_source[ph] <- "scientific name placeholder"
    cat(sprintf("%s: %d unnamed rows given their scientific name as a placeholder\n", m, length(ph))) }

  if (!DRY) {
    dir.create(REV, showWarnings = FALSE, recursive = TRUE)
    tmp <- tempfile(); write_csv(res, tmp, na = "NA"); b <- readLines(tmp, warn = FALSE, encoding = "UTF-8"); b[1] <- sub("^row,", ",", b[1])
    con <- file(file.path(OUT, k$file), "wb"); writeLines(enc2utf8(b), con, sep = "\n", useBytes = TRUE); close(con)
    write_lf <- function(x, p) { tmp <- tempfile(); write_csv(x, tmp, na = ""); bb <- readBin(tmp, "raw", file.size(tmp))
      # a review list that is open in Excel cannot be overwritten; warn and carry on (the main files are what matter)
      tryCatch(writeBin(bb[bb != as.raw(13)], p), error = function(e) warning("could not write ", p, " (open in another program?) - close it and run again", call. = FALSE)) }
    # species_new_since_previous_file and carried_empty compare with the previous file, which a re-run
    # has overwritten; keep the earlier answer for rows already on the list.
    rp <- file.path(REV, sprintf("%s_rows_needing_names.csv", k$tag))
    if (file.exists(rp)) { prev <- read_csv(rp, show_col_types = FALSE, na = character(), col_types = cols(.default = col_character()))
      mm <- match(review$asv, prev$asv); hit <- !is.na(mm)
      review$species_new_since_previous_file[hit] <- prev$species_new_since_previous_file[mm[hit]] == "TRUE"
      review$carried_empty[hit] <- prev$carried_empty[mm[hit]] == "TRUE" }
    write_lf(review, rp)
    write_lf(generated, file.path(REV, sprintf("%s_generated_names.csv", k$tag)))
    write_lf(needs_broad, file.path(REV, sprintf("%s_rows_needing_common_name_broad.csv", k$tag)))
    if (!is.null(group_flags)) write_lf(group_flags, file.path(REV, sprintf("%s_name_vs_group_flags.csv", k$tag)))   # rewritten every run: it compares with the groups table, not the previous file
    # These two lists describe what changed relative to the previous file, and the previous file is the
    # one a re-run has just overwritten. So they accumulate: new entries are added to what is already
    # there (a re-run adds nothing and loses nothing). Delete an entry once it has been reviewed, or
    # delete the file to start the list afresh.
    write_lf_accumulate <- function(x, p, key) {
      if (file.exists(p)) { prev <- read_csv(p, show_col_types = FALSE, na = character(), col_types = cols(.default = col_character()))
        x <- bind_rows(prev, mutate(x, across(everything(), as.character))) |> distinct(across(all_of(key)), .keep_all = TRUE) }
      write_lf(x, p) }
    write_lf_accumulate(retired, file.path(REV, sprintf("%s_retired_rows.csv", k$tag)), c("asv", "taxon"))
    write_lf_accumulate(changed, file.path(REV, sprintf("%s_carried_names_species_changed.csv", k$tag)), c("taxon_now", "taxon_when_named", "common_name"))
  }
}
if (!DRY && length(summary_rows)) { x <- bind_rows(summary_rows) |> mutate(run = format(Sys.time(), "%Y-%m-%d %H:%M"), .before = 1)   # appended: one block of rows per run
  sp <- file.path(REV, "summary.csv"); if (file.exists(sp)) x <- bind_rows(mutate(read_csv(sp, show_col_types = FALSE, col_types = cols(.default = col_character())), across(everything(), as.character)), mutate(x, across(everything(), as.character)))
  tmp <- tempfile(); write_csv(x, tmp); bb <- readBin(tmp, "raw", file.size(tmp)); writeBin(bb[bb != as.raw(13)], file.path(REV, "summary.csv")) }
cat(if (DRY) "DRY RUN: nothing written\n" else "written to data/outputs/common-names/\n")
