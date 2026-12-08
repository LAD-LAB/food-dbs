# =============================================================================
# Indistinguishable species groups
#
# Finds the species in a reference release that cannot be told apart with the
# amplicon, and writes three tables:
#   species_groups_<suffix>.csv        one row per species per marker
#   groups_<suffix>.csv                one row per group of >= 2 species
#   12SV5_rank_collapse_map_<suffix>.csv  the lookup for agglomerating 12S results
#
# Usage (from the repo root):
#   Rscript "code/Indistinguishable groups.R" . _v2026.12
#   Rscript "code/Indistinguishable groups.R" . -          # the date-less files the pipeline writes
# Markers with no reference file for the suffix are skipped. Run this BEFORE code/Common names.R, which reads
# species_groups<suffix>.csv to flag common names that cover fewer species than their group (the pipeline and
# Extend notebooks do this in order, and QC check 13 fails if the table does not cover the reference).
#
# What "cannot be told apart" means here
#   Amplicons are compared AFTER trimming the primer sites (g/h and 12SV5), because
#   denoised ASVs have their primers removed. trnL c/d is already primer-trimmed.
#   Two species are in the same group when
#     (a) a sequence is identical in both, or
#     (b) a sequence of one is a substring of a longer sequence of the other (the
#         trnL harmonization workflow matches ASVs by substring), and, as a second,
#         more cautious grouping for g/h and 12SV5 only,
#     (c) sequences from the two species differ by one edit or less.
#   Groups are the connected components of those links, so every species belongs
#   to at most one group and a group can be collapsed to one name consistently.
#   Records with a core shorter than MINCORE bp, or without a binomial species
#   name, are not analysed.
# Limits: this reflects only what the reference contains. A species with one record
#   may have variation nobody has sequenced, a mislabelled record can create a false
#   group, and ASVs shorter than the reference amplicon are more ambiguous than shown.
# =============================================================================

suppressMessages(library(Biostrings))
args  <- commandArgs(trailingOnly = TRUE)
REPO  <- if (length(args) >= 1) args[1] else "."
SFX   <- if (length(args) >= 2) args[2] else "_v2026.12"
if (SFX %in% c("-", "")) SFX <- ""                    # "-" = the date-less files the pipeline writes (as in Common names.R and the QC gate)
OUT   <-file.path(REPO, "data", "outputs", "indistinguishable-groups")
D     <- file.path(REPO, "data", "outputs", "dada2-compatible")
MINCORE <- 25
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

MARKERS <- list(
  `trnL g/h` = list(dir = "trnL",   seq = "trnLGH%s.fasta", tax = "trnLGH_taxonomy%s.fasta", trim = c(17, 22), near = TRUE),
  `trnL c/d` = list(dir = "trnLCD", seq = "trnLCD%s.fasta", tax = "trnLCD_taxonomy%s.fasta", trim = c(0, 0),   near = FALSE),
  `12SV5`    = list(dir = "12Sv5",  seq = "12Sv5%s.fasta",  tax = "12Sv5_taxonomy%s.fasta",  trim = c(18, 18), near = TRUE))

# ---- common names from the food list ---------------------------------------
foods <- read.csv(file.path(REPO, "data", "inputs", "human-foods.csv"), stringsAsFactors = FALSE,
                  fileEncoding = "UTF-8-BOM", check.names = FALSE)
cn <- rbind(data.frame(sp = foods$scientific_name, cn = foods$common_name, stringsAsFactors = FALSE),
            data.frame(sp = foods$build_name,      cn = foods$common_name, stringsAsFactors = FALSE))
cn <- cn[!is.na(cn$sp) & nzchar(cn$sp) & !is.na(cn$cn) & nzchar(cn$cn), ]
cn <- cn[!duplicated(paste(cn$sp, cn$cn)), ]
names_of <- function(spv) lapply(spv, function(s) unique(cn$cn[cn$sp == s]))

# ---- helpers -----------------------------------------------------------------
# connected components over `nodes`, linked by e1[i] -- e2[i]
components <- function(nodes, e1, e2) {
  parent <- setNames(nodes, nodes)
  find <- function(x) { while (parent[[x]] != x) { parent[[x]] <<- parent[[parent[[x]]]]; x <- parent[[x]] }; x }
  for (i in seq_along(e1)) { a <- find(e1[i]); b <- find(e2[i]); if (a != b) parent[[a]] <- b }
  vapply(nodes, find, "")
}
RANKS <- c("species", "genus", "family", "order", "class", "phylum")
lowest_shared <- function(lin) {
  for (r in RANKS) { v <- unique(lin[[r]]); if (length(v) == 1 && !is.na(v) && v != "NA") return(c(rank = r, taxon = v)) }
  c(rank = "none", taxon = NA_character_)
}
# pairs of sequences within one edit (deletion-neighbourhood index, then verified)
near1_pairs <- function(u) {
  keys <- vector("list", length(u))
  for (i in seq_along(u)) { s <- u[i]; n <- nchar(s)
    keys[[i]] <- unique(c(s, vapply(seq_len(n), function(k) paste0(substr(s, 1, k - 1), substr(s, k + 1, n)), ""))) }
  k <- unlist(keys); id <- rep(seq_along(u), lengths(keys)); sp <- split(id, k); sp <- sp[lengths(sp) > 1]
  pr <- unique(do.call(rbind, lapply(sp, function(v) t(combn(unique(v), 2)))))
  if (is.null(pr)) return(matrix(0L, 0, 2))
  d <- mapply(function(a, b) adist(u[a], u[b])[1, 1], pr[, 1], pr[, 2]); pr[d <= 1, , drop = FALSE]
}
# group -> a suggested common name (the rule is in code/functions/compose_group_name.R, shared with code/Common names.R)
source(file.path(REPO, "code", "functions", "compose_group_name.R"))
suggest_name <- function(sp, tax_rank, taxon) {
  nm <- vapply(names_of(sp), function(v) if (length(v)) v[1] else NA_character_, "")
  compose_group_name(nm, taxon, tax_rank)
}

all_sp <- list(); all_grp <- list()
for (m in names(MARKERS)) {
  cfg <- MARKERS[[m]]; message("== ", m)
  # a run that built or extended only some markers has no files for the others: skip them
  if (!file.exists(file.path(D, cfg$dir, sprintf(cfg$seq, SFX)))) { message("   no reference file for suffix '", SFX, "' - skipped"); next }
  a <- readDNAStringSet(file.path(D, cfg$dir, sprintf(cfg$seq, SFX))); t <- readDNAStringSet(file.path(D, cfg$dir, sprintf(cfg$tax, SFX)))
  stopifnot(length(a) == length(t))
  f <- strsplit(names(t), ";", fixed = TRUE); g <- function(i) vapply(f, function(x) if (length(x) >= i) x[i] else NA_character_, "")
  df <- data.frame(acc = sub(" .*$", "", names(a)), species = g(7), genus = g(6), family = g(5), order = g(4), class = g(3), phylum = g(2),
                   core = substr(as.character(a), cfg$trim[1] + 1, width(a) - cfg$trim[2]), stringsAsFactors = FALSE)
  ok <- !is.na(df$species) & df$species != "NA" & grepl(" ", df$species) & !grepl("synthetic", df$species) & nchar(df$core) >= MINCORE
  message("   records ", nrow(df), ", analysed ", sum(ok)); df <- df[ok, ]
  spp <- sort(unique(df$species)); lin <- unique(df[, c("species", "genus", "family", "order", "class", "phylum")])
  U <- unique(df$core); sp_of <- lapply(split(df$species, df$core)[U], unique)
  # (a) identical
  multi <- U[lengths(sp_of) > 1]
  e1 <- unlist(lapply(multi, function(s) rep(sp_of[[s]][1], length(sp_of[[s]]) - 1))); e2 <- unlist(lapply(multi, function(s) sp_of[[s]][-1]))
  # (b) substring
  c1 <- character(); c2 <- character()
  for (i in seq_along(U)) { j <- which(grepl(U[i], U, fixed = TRUE)); j <- j[j != i]
    for (jj in j) { pr <- expand.grid(sp_of[[U[i]]], sp_of[[U[jj]]], stringsAsFactors = FALSE); pr <- pr[pr[, 1] != pr[, 2], ]
      if (nrow(pr)) { c1 <- c(c1, pr[, 1]); c2 <- c(c2, pr[, 2]) } } }
  comp_ex <- components(spp, c(e1, c1), c(e2, c2))
  # (c) one edit
  n1 <- character(); n2 <- character()
  if (cfg$near) { pr <- near1_pairs(U)
    for (k in seq_len(nrow(pr))) { x <- expand.grid(sp_of[[U[pr[k, 1]]]], sp_of[[U[pr[k, 2]]]], stringsAsFactors = FALSE); x <- x[x[, 1] != x[, 2], ]
      if (nrow(x)) { n1 <- c(n1, x[, 1]); n2 <- c(n2, x[, 2]) } } }
  comp_n1 <- if (cfg$near) components(spp, c(e1, c1, n1), c(e2, c2, n2)) else rep(NA_character_, length(spp)); names(comp_n1) <- spp
  # group tables
  make_groups <- function(comp, prefix) {
    comp <- comp[spp]; sz <- table(comp); ids <- names(sz)[sz > 1]
    gt <- do.call(rbind, lapply(ids, function(id) { s <- sort(names(comp)[comp == id]); l <- lin[lin$species %in% s, ]; ls <- lowest_shared(l)
      data.frame(species = paste(s, collapse = "; "), n_species = length(s), n_genera = length(unique(l$genus)), genera = paste(sort(unique(l$genus)), collapse = "; "),
                 families = paste(sort(unique(l$family)), collapse = "; "), lowest_shared_rank = ls[["rank"]], collapse_taxon = ls[["taxon"]], stringsAsFactors = FALSE) }))
    if (is.null(gt)) return(NULL)
    gt <- gt[order(-gt$n_species, gt$species), ]; gt$group_id <- sprintf("%s_%s%03d", gsub("[ /]", "", m), prefix, seq_len(nrow(gt))); gt }
  gt <- make_groups(comp_ex, "G"); gn <- if (cfg$near) make_groups(comp_n1, "N") else NULL
  sp_to <- function(gtab) { v <- list(); if (!is.null(gtab)) for (k in seq_len(nrow(gtab))) for (s in strsplit(gtab$species[k], "; ", fixed = TRUE)[[1]]) v[[s]] <- gtab[k, ]; v }
  # group common names (from the primary, exact/substring grouping)
  gt$suggested_common_name <- NA_character_; gt$common_name_basis <- NA_character_
  for (k in seq_len(nrow(gt))) { r <- suggest_name(strsplit(gt$species[k], "; ", fixed = TRUE)[[1]], gt$lowest_shared_rank[k], gt$collapse_taxon[k]); gt$suggested_common_name[k] <- r[["name"]]; gt$common_name_basis[k] <- r[["basis"]] }
  gt$all_common_names <- vapply(strsplit(gt$species, "; ", fixed = TRUE), function(s) paste(unique(unlist(names_of(s))), collapse = " | "), "")
  gt$review_flag <- ifelse(gt$lowest_shared_rank %in% c("order", "class", "phylum", "none"), "shared rank above family: check for mislabelled records", "")
  gt$marker <- m
  mex <- sp_to(gt); mn1 <- sp_to(gn)
  # species table
  st <- do.call(rbind, lapply(spp, function(s) { d <- df[df$species == s, ]; cs <- unique(d$core); uniq <- vapply(cs, function(z) length(sp_of[[z]]) == 1, TRUE)
    ge <- mex[[s]]; gnn <- mn1[[s]]; own <- names_of(s)[[1]]
    data.frame(marker = m, species = s, genus = d$genus[1], family = d$family[1], n_records = nrow(d), n_distinct_sequences = length(cs), n_sequences_unique_to_species = sum(uniq),
      status_exact_identity = if (all(uniq)) "distinguishable" else if (any(uniq)) "partly shared" else "never distinguishable (all sequences shared)",
      group_id = if (is.null(ge)) NA_character_ else ge$group_id, n_species_in_group = if (is.null(ge)) 1L else ge$n_species,
      group_lowest_shared_rank = if (is.null(ge)) "species" else ge$lowest_shared_rank, collapse_taxon = if (is.null(ge)) s else ge$collapse_taxon,
      group_id_1edit = if (!cfg$near) NA_character_ else if (is.null(gnn)) NA_character_ else gnn$group_id, n_species_in_group_1edit = if (!cfg$near) NA_integer_ else if (is.null(gnn)) 1L else gnn$n_species,
      group_lowest_shared_rank_1edit = if (!cfg$near) NA_character_ else if (is.null(gnn)) "species" else gnn$lowest_shared_rank, collapse_taxon_1edit = if (!cfg$near) NA_character_ else if (is.null(gnn)) s else gnn$collapse_taxon,
      common_name = paste(own, collapse = " | "), group_common_name = if (is.null(ge)) (if (length(own)) own[1] else s) else ge$suggested_common_name,
      group_common_name_basis = if (is.null(ge)) (if (length(own)) "species common name" else "no common name: scientific name") else ge$common_name_basis,
      review_flag = if (is.null(ge)) "" else ge$review_flag, stringsAsFactors = FALSE) }))
  all_sp[[m]] <- st; all_grp[[m]] <- if (is.null(gn)) gt else { gn$suggested_common_name <- NA_character_; gn$common_name_basis <- NA_character_; gn$all_common_names <- NA_character_; gn$review_flag <- ""; gn$marker <- m; gn$type <- "within 1 edit"; gt$type <- "identical or substring"; rbind(gt, gn[, names(gt)]) }
  if (!"type" %in% names(all_grp[[m]])) all_grp[[m]]$type <- "identical or substring"
  message(sprintf("   species %d | in a group (identical/substring) %d | groups %d", nrow(st), sum(st$n_species_in_group > 1), nrow(gt)))
}
if (!length(all_sp)) stop("no reference files found for suffix '", SFX, "' under ", D)
sp <- do.call(rbind, all_sp); gr <- do.call(rbind, all_grp)
gr <- gr[, c("marker", "type", "group_id", "n_species", "species", "n_genera", "genera", "families", "lowest_shared_rank", "collapse_taxon", "suggested_common_name", "common_name_basis", "all_common_names", "review_flag")]

# ---- 12SV5 rank-collapse map -------------------------------------------------
s12 <- sp[sp$marker == "12SV5", ]
map <- data.frame(species = s12$species, genus = s12$genus, family = s12$family,
  collapse_rank = s12$group_lowest_shared_rank, collapse_taxon = s12$collapse_taxon, group_id = s12$group_id, n_species_in_group = s12$n_species_in_group,
  collapse_rank_1edit = s12$group_lowest_shared_rank_1edit, collapse_taxon_1edit = s12$collapse_taxon_1edit, group_id_1edit = s12$group_id_1edit, n_species_in_group_1edit = s12$n_species_in_group_1edit,
  group_common_name = s12$group_common_name, review_flag = s12$review_flag, stringsAsFactors = FALSE)
map <- map[order(map$species), ]

w <- function(d, f) { con <- file(f, "wb"); writeBin(as.raw(c(0xEF, 0xBB, 0xBF)), con); close(con)
  suppressWarnings(write.table(d, f, sep = ",", row.names = FALSE, qmethod = "double", fileEncoding = "UTF-8", append = TRUE, col.names = TRUE, eol = "\n")) }
sp <- sp[order(sp$marker, is.na(sp$group_id), sp$group_id, sp$species), ]
w(sp,  file.path(OUT, paste0("species_groups", SFX, ".csv")))
w(gr,  file.path(OUT, paste0("groups", SFX, ".csv")))
w(map, file.path(OUT, paste0("12SV5_rank_collapse_map", SFX, ".csv")))
message("wrote ", nrow(sp), " species rows, ", nrow(gr), " group rows, ", nrow(map), " map rows to ", OUT)
