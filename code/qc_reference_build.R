#!/usr/bin/env Rscript
# =============================================================================
# qc_reference_build.R  --  post-build sanity gate for the FoodSeq reference DBs
# -----------------------------------------------------------------------------
# Run this AFTER any reference rebuild (cluster or local) and BEFORE trusting or
# shipping the output. The May 2026 build shipped three silent failures that
# raised no error -- kingdom field 100% NA, the synthetic control dropped, and a
# positive-control species (Rhacodactylus leachianus) lost between versions.
# Each check below targets one of those failure modes plus general sanity.
#
# Usage:
#   Rscript code/qc_reference_build.R [REPO_DIR] [CURRENT_SUFFIX] [PREVIOUS_SUFFIX]
# If REPO_DIR is omitted, uses the current working directory.
#
# CURRENT_SUFFIX / PREVIOUS_SUFFIX select which build to check and which to
# compare against, as filename suffixes (e.g. "_v2026.12"). Pass "-" for the
# date-less filenames the pipeline itself writes (trnLGH_taxonomy.fasta etc.).
# Defaults: CURRENT "_May2026", PREVIOUS "-".
#
# NOTE the pipeline OVERWRITES the date-less files in place, so right after a
# rebuild those hold the NEW build, not the old baseline:
#   on the cluster, straight after a rebuild:   ... .  -  _May2026
#   locally, after archiving outputs by date:   ... .  _v2026.12  _Nov2026
#   (a previous build that has been archived is found in archive/<suffix>/,
#    e.g. archive/nov2026/)
#
# Coverage ratchet (check 6b): pins trnL and 12S to a FIXED legacy baseline
# (archive/dateless/*_taxonomy.fasta) rather than "the previous build". Any
# human-foods.csv species that was in the legacy reference, in an on-target
# phylum, and is now absent FAILS the gate unless data/inputs/known-absent-species.csv
# documents why (synonym, no amplicon, ...). Comparing only to the previous build
# let ~200 species vanish unnoticed, because each build was compared with a
# predecessor that had already lost them.
#
# Exit code 0 = all checks passed; 1 = one or more FAILs (usable in CI / SLURM).
# =============================================================================

suppressWarnings(suppressMessages({
  ok <- requireNamespace("Biostrings", quietly = TRUE)
}))
if (!ok) stop("Biostrings is required. install via BiocManager::install('Biostrings').")

args     <- commandArgs(trailingOnly = TRUE)
repo_dir <- if (length(args) >= 1) args[[1]] else getwd()

parse_sfx <- function(x) if (x %in% c("-", "")) "" else x
cur_sfx   <- if (length(args) >= 2) parse_sfx(args[[2]]) else "_May2026"
prev_sfx  <- if (length(args) >= 3) parse_sfx(args[[3]]) else ""
if (identical(cur_sfx, prev_sfx))
  stop("CURRENT_SUFFIX and PREVIOUS_SUFFIX are both '", cur_sfx,
       "' - a build cannot be compared against itself.")

# Optional 4th argument: comma-separated subset of markers to check. Needed by
# the extension workflow, which updates one marker at a time - without it, a
# successful single-marker extension reports FAIL for the markers that have no
# file under the new suffix, which teaches people to ignore the gate.
ALL_MARKERS <- c("trnL", "trnLCD", "12S")
markers <- if (length(args) >= 4) trimws(strsplit(args[[4]], ",")[[1]]) else ALL_MARKERS
unknown <- setdiff(markers, ALL_MARKERS)
if (length(unknown))
  stop("Unknown marker(s): ", paste(unknown, collapse = ", "),
       ". Valid: ", paste(ALL_MARKERS, collapse = ", "))

d2 <- file.path(repo_dir, "data", "outputs", "dada2-compatible")
inputs <- file.path(repo_dir, "data", "inputs")

# A previous build that has been archived no longer sits beside the current one.
# If the file is not where the live builds are, look for it in archive/<suffix>/
# (e.g. "_Aug2026" -> archive/aug2026/), so archiving a release does not
# silently turn the record-count and species-drop checks into a skipped WARN.
in_archive <- function(path) {
  if (file.exists(path) || prev_sfx == "") return(path)
  alt <- file.path(d2, "archive", tolower(sub("^_", "", prev_sfx)), basename(path))
  if (file.exists(alt)) alt else path
}

# ---- tolerances (edit to taste) --------------------------------------------
COUNT_TOLERANCE <- 0.25   # allowed fractional change vs the previous build
NA_RANK_MAX     <- 0.99   # fail if any rank is >= this fraction NA
STAPLES <- list(
  trnL   = c("Triticum", "Oryza", "Zea mays", "Solanum", "Brassica"),
  trnLCD = c("Triticum", "Oryza", "Zea mays", "Solanum", "Brassica"),
  `12S`  = c("Bos taurus", "Gallus gallus", "Sus scrofa", "Salmo", "Oncorhynchus")
)
RANKS <- c("superkingdom","phylum","class","order","family",
           "genus","species","subspecies","varietas","forma")

# ---- expected clades per marker (allowlist) --------------------------------
# Every reference record's PHYLUM should fall inside its marker's allowlist.
# Anything outside is off-target: bacterial / viral / parasite contamination
# that leaked in (e.g. the May 2026 12S build carried Pseudomonadota, Bacillota,
# and several *viricota records that hijacked fish assignments). An allowlist is
# used deliberately over a denylist so an UNKNOWN future contaminant phylum is
# still caught.
ALLOWED_PHYLA <- list(
  # Cyanobacteriota is legitimate for trnL: Arthrospira platensis (spirulina)
  # and Nostoc flagelliforme (fat choy) are edible cyanobacteria on the food
  # list, and both carry trnL records in the reference.
  trnL  = c("Streptophyta", "Cyanobacteriota"),
  trnLCD = c("Streptophyta", "Cyanobacteriota"),
  # Chordata only — lab decision 2026-08-13: 12SV5 is a vertebrate marker,
  # and invertebrate reference records proved inert in production data
  # (2 ASVs / 15 reads across 385M reads). Records from builds predating
  # this decision (2025, May 2026) contain shrimp/crab/jellyfish and will
  # flag here; that is expected. Keep in sync with allowed_phyla_12S in
  # foodseq_reference_pipeline.Rmd.
  `12S` = c("Chordata")
)

# ---- helpers ----------------------------------------------------------------
n_fail <- 0L; n_warn <- 0L
say  <- function(status, msg) {
  tag <- switch(status, PASS = "[PASS]", FAIL = "[FAIL]", WARN = "[WARN]", INFO = "[ .. ]")
  if (status == "FAIL") n_fail <<- n_fail + 1L
  if (status == "WARN") n_warn <<- n_warn + 1L
  cat(sprintf("%s %s\n", tag, msg))
}

read_headers <- function(path) {
  if (!file.exists(path)) return(NULL)
  ln <- readLines(path, warn = FALSE)
  sub("^>", "", ln[startsWith(ln, ">")])
}

# ---- per-marker checks ------------------------------------------------------
check_marker <- function(marker, tax_fasta, seq_fasta, prev_fasta,
                         fail_controls, warn_controls, staples, n_fields,
                         optional = FALSE, legacy_fasta = NULL, ratchet_fail = TRUE,
                         primers = NULL, cn_file = NULL, groups_file = NULL, groups_marker = NULL) {
  cat(sprintf("\n===== %s : %s =====\n", marker, basename(tax_fasta)))
  hdr <- read_headers(tax_fasta)
  if (is.null(hdr)) {
    # optional markers (e.g. trnLCD before its first build) skip quietly;
    # required markers missing their taxonomy FASTA are a hard failure.
    if (optional) say("INFO", "not built yet - skipping")
    else say("FAIL", paste("taxonomy FASTA not found:", tax_fasta))
    return(invisible())
  }

  n <- length(hdr)
  say("INFO", sprintf("%d records", n))

  # 1. field count -- every header must have exactly n_fields ;-delimited fields
  nf <- lengths(strsplit(hdr, ";", fixed = TRUE))
  if (all(nf == n_fields)) say("PASS", sprintf("all headers have %d taxonomy fields", n_fields))
  else say("FAIL", sprintf("header field count varies: %s (expected %d)",
                           paste(sort(unique(nf)), collapse = ","), n_fields))

  # 2. no rank almost entirely NA  (the kingdom-NA regression)
  mat <- do.call(rbind, strsplit(hdr, ";", fixed = TRUE))
  mat <- mat[, seq_len(min(ncol(mat), length(RANKS))), drop = FALSE]
  colnames(mat) <- RANKS[seq_len(ncol(mat))]
  na_frac <- apply(mat, 2, function(col) mean(is.na(col) | col == "NA" | col == ""))
  bad <- na_frac[na_frac >= NA_RANK_MAX]
  # controls legitimately carry NA in subspecies/varietas/forma, so only flag
  # ranks kingdom..species (the taxonomically meaningful ones)
  meaningful <- intersect(names(bad), RANKS[1:7])
  if (length(meaningful) == 0)
    say("PASS", "no meaningful rank is >=99% NA")
  else
    say("FAIL", sprintf("rank(s) almost entirely NA: %s",
                        paste(sprintf("%s=%.0f%%", meaningful, 100*na_frac[meaningful]),
                              collapse = ", ")))

  # 3a. controls defined in controls.csv -- REQUIRED (hard FAIL if missing)
  for (ctl in fail_controls) {
    if (any(grepl(ctl, hdr, fixed = TRUE)))
      say("PASS", sprintf("control present: %s", ctl))
    else
      say("FAIL", sprintf("control MISSING (defined in controls.csv): %s", ctl))
  }
  # 3b. positive-control species named in the wet-lab protocol but NOT yet in
  # controls.csv -- surfaced as WARN, since whether they belong in the reference
  # is an open curation decision (see control.12S in Pipeline-to-Phyloseq.Rmd).
  for (ctl in warn_controls) {
    if (any(grepl(ctl, hdr, fixed = TRUE)))
      say("PASS", sprintf("protocol control present: %s", ctl))
    else
      say("WARN", sprintf("protocol control absent (undecided): %s", ctl))
  }

  # 4. staple foods present and resolved (not all-NA lineage)
  for (st in staples) {
    if (any(grepl(st, hdr, fixed = TRUE)))
      say("PASS", sprintf("staple present: %s", st))
    else
      say("WARN", sprintf("staple not found: %s", st))
  }

  # 5. record count vs previous build
  prev <- read_headers(prev_fasta)
  if (is.null(prev)) {
    say("WARN", sprintf("no previous build found (%s): record-count and species-drop checks SKIPPED", basename(prev_fasta)))
  } else {
    delta <- (n - length(prev)) / length(prev)
    msg <- sprintf("record count %d vs previous %d (%+.1f%%)", n, length(prev), 100*delta)
    if (abs(delta) <= COUNT_TOLERANCE) say("PASS", msg)
    else say("WARN", paste(msg, sprintf("- exceeds +/-%.0f%%; confirm this is intended",
                                         100*COUNT_TOLERANCE)))

    # 6. taxa present before but absent now (the dropped-gecko failure mode)
    sp_now  <- mat[, "species"]
    prev_mat <- do.call(rbind, strsplit(prev, ";", fixed = TRUE))
    if (ncol(prev_mat) >= 7) {
      sp_prev <- prev_mat[, 7]
      lost <- setdiff(unique(sp_prev), unique(sp_now))
      lost <- lost[!is.na(lost) & lost != "NA"]
      if (length(lost) == 0)
        say("PASS", "no species present in previous build is missing now")
      else
        say("WARN", sprintf("%d species dropped since previous build (e.g. %s)",
                            length(lost), paste(head(lost, 5), collapse = ", ")))
    }
  }

  # 6b. food-list coverage ratchet against the LEGACY baseline
  # Check 6 only compares with ONE previous build chosen by filename suffix, and
  # only WARNs. That let 10 cod/pollock/tuna species (in the 2025 reference but
  # absent from the Aug 2026 build) pass the gate: the runs compared a build
  # against a predecessor that already lacked them, so "nothing lost since
  # the previous build" was true and meaningless. This check instead pins the
  # comparison to a fixed legacy baseline and to the food list itself:
  #   every species that (a) is on human-foods.csv, (b) is in an on-target phylum
  #   and (c) had a record in the legacy reference MUST be in this build, unless
  #   data/inputs/known-absent-species.csv documents why not. Undocumented
  #   losses FAIL. A species recovered later simply stops being flagged; entries
  #   in the allowlist that are now present are reported so it can be pruned.
  if (is.null(legacy_fasta)) {
    say("INFO", "coverage ratchet: no legacy baseline kept for this marker - skipped")
  } else if (!file.exists(legacy_fasta) || is.null(food_all)) {
    say(if (ratchet_fail) "FAIL" else "WARN",
        sprintf("coverage ratchet CANNOT RUN: %s not found - a silent skip is how species were lost unnoticed",
                if (!file.exists(legacy_fasta)) basename(legacy_fasta) else "data/inputs/human-foods.csv"))
  } else {
    leg      <- read_headers(legacy_fasta)
    leg_mat  <- do.call(rbind, strsplit(leg, ";", fixed = TRUE))
    leg_sp   <- leg_mat[, 7]
    leg_ph   <- leg_mat[, 2]
    in_scope <- leg_ph %in% ALLOWED_PHYLA[[marker]] & !is.na(leg_sp) & leg_sp != "NA"
    expected <- intersect(unique(leg_sp[in_scope]), food_all)
    present  <- unique(mat[, "species"])
    lost     <- setdiff(expected, present)
    # covered under a synonym: the name differs but the build holds the sequences
    via_syn  <- lost[vapply(lost, function(s) any(food_syn[[s]] %in% present), logical(1))]
    lost     <- setdiff(lost, via_syn)
    ka       <- if (is.null(known_absent)) character(0) else
                  known_absent$species[known_absent$marker == marker_key(marker)]
    undoc    <- setdiff(lost, ka)
    if (length(undoc) == 0) {
      say("PASS", sprintf("coverage ratchet: all %d food-list species in the legacy build are present (%d under a synonym via build_name, %d documented as absent)",
                          length(expected), length(via_syn), length(intersect(lost, ka))))
    } else {
      say(if (ratchet_fail) "FAIL" else "WARN",
          sprintf("coverage ratchet: %d food-list species in the legacy build are absent and undocumented (e.g. %s). Recover them, or record why in data/inputs/known-absent-species.csv",
                  length(undoc), paste(head(undoc, 5), collapse = ", ")))
    }
    # a build_name that is no longer in the build means the synonym mapping is stale
    syn_here  <- food_syn[names(food_syn) %in% food_df$scientific_name[food_df$category == c(trnL = "plant", `12S` = "animal")[[marker]]]]
    syn_stale <- names(syn_here)[!vapply(syn_here, function(b) any(b %in% present), logical(1)) &
                                 !(names(syn_here) %in% present)]
    if (length(syn_stale))
      say("WARN", sprintf("build_name in human-foods.csv names a taxon not in this build for %d species (e.g. %s)",
                          length(syn_stale), paste(head(syn_stale, 5), collapse = ", ")))
    stale <- intersect(ka, unique(mat[, "species"]))
    if (length(stale))
      say("INFO", sprintf("known-absent-species.csv lists %d species now present - prune: %s",
                          length(stale), paste(head(stale, 5), collapse = ", ")))
  }

  # 7. off-target clade -- every record's phylum must be in the marker's
  # allowlist. Anything else is bacterial / viral / parasite contamination.
  # (Catches the cross-kingdom decoys; does NOT catch same-clade mislabels --
  # that is what check 8 is for.)
  allowed   <- ALLOWED_PHYLA[[marker]]
  ph        <- mat[, "phylum"]
  is_na_ph  <- is.na(ph) | ph == "NA" | ph == ""
  is_ctl    <- ph %in% fail_controls | grepl("synthetic", ph, ignore.case = TRUE)
  offtarget <- !is_na_ph & !is_ctl & !(ph %in% allowed)
  if (!any(offtarget)) {
    say("PASS", "all records fall within expected clades (no bacterial/viral/parasite phyla)")
  } else {
    tab <- sort(table(ph[offtarget]), decreasing = TRUE)
    say("FAIL", sprintf("%d off-target record(s) with non-target phylum: %s",
                        sum(offtarget),
                        paste(sprintf("%s=%d", names(tab), as.integer(tab)), collapse = ", ")))
  }
  n_unres <- sum(is_na_ph & !is_ctl)
  if (n_unres > 0) say("WARN", sprintf("%d record(s) have no phylum (unresolved)", n_unres))

  # 8. accession integrity + queried-vs-resolved genus consistency
  # The sequence FASTA header is "<accession> <species>". Some 2026 records
  # carry a bare GENUS name where the accession should be; where that genus does
  # not match the resolved species' genus, the sequence is mislabelled (e.g.
  # Esox -> Salmo salar, Engraulis -> Salimicrobium jeotgali). This is the ONLY
  # check that catches same-clade (fish-for-fish) mislabels, which pass every
  # taxonomic filter because both organisms are vertebrates.
  seq_hdr <- read_headers(seq_fasta)
  if (is.null(seq_hdr)) {
    say("INFO", sprintf("sequence FASTA not found (%s); skipping accession check",
                        basename(seq_fasta)))
  } else {
    acc_field <- sub("\\s.*$", "", seq_hdr)     # first whitespace-delimited token
    sp        <- sub("^\\S+\\s*", "", seq_hdr)   # remainder = species name
    sp_genus  <- sub("\\s.*$", "", sp)
    # Controls are lab constructs, not NCBI records: controls.csv gives them an
    # identifier like "synthetic_trnL_ASV", which has no digits and so trips the
    # bare-genus test, and whose first token never equals the label's first word.
    # Exempt them, as check 7 does. (The 12S control escaped this only by
    # accident -- "synthetic_12S_ASV" happens to contain digits.)
    is_ctl_seq <- sp %in% fail_controls | grepl("synthetic", sp, ignore.case = TRUE)
    bare      <- !grepl("[0-9]", acc_field) & !is_ctl_seq  # a real accession contains digits
    if (!any(bare)) {
      say("PASS", "all sequence records carry a real accession identifier")
    } else {
      say("WARN", sprintf("%d record(s) have a bare genus name where an accession should be",
                          sum(bare)))
      mism <- bare & (acc_field != sp_genus)
      if (!any(mism)) {
        say("PASS", "every bare-genus record's queried genus matches its resolved species")
      } else {
        ex <- head(sprintf("%s->%s", acc_field[mism], sp[mism]), 6)
        say("FAIL", sprintf("%d record(s) queried-genus != resolved-genus (mislabel): %s",
                            sum(mism), paste(ex, collapse = "; ")))
      }
    }
  }

  # 9. orientation
  # The pipeline stores every amplicon forward-primer-first (A9 / B8). A record
  # that starts with the REVERSE primer is reverse-complemented: DADA2's
  # assignTaxonomy() only matches the forward strand by default, so reads of that
  # species would silently fail to classify. Extend reference.Rmd originally
  # skipped the orientation step, and this check exists because it went
  # unnoticed for three recovery rounds. Same rule and mismatch tolerance as A9/B8.
  if (!is.null(primers) && file.exists(seq_fasta)) {
    sq <- Biostrings::readDNAStringSet(seq_fasta)
    starts_with <- function(p) {
      p <- Biostrings::DNAString(p)
      m <- Biostrings::vmatchPattern(p, sq, max.mismatch = floor(0.2 * length(p)), fixed = TRUE)
      vapply(Biostrings::startIndex(m), function(s) length(s) > 0 && min(s) <= 1, logical(1))
    }
    f_ok <- starts_with(primers$fwd); r_ok <- starts_with(primers$rev)
    reversed <- r_ok & !f_ok
    if (!any(reversed)) {
      say("PASS", sprintf("orientation: %d record(s) start with the forward primer, none with the reverse", sum(f_ok)))
    } else {
      say("FAIL", sprintf("%d record(s) are reverse-complemented (start with the reverse primer): %s",
                          sum(reversed), paste(head(sub("[[:space:]].*$", "", names(sq)[reversed]), 6), collapse = ", ")))
    }
  }

  # 9b. strand, judged by sequence content rather than primers
  # Check 9 only sees records that START with a primer. A primer-trimmed record
  # has neither, so a reversed one passes it: 88 human host-taxon controls from
  # data/inputs/controls.csv were stored reverse-complemented through v2026.11
  # without any check noticing. Here the records that start with the forward
  # primer define the forward strand, and a primer-less record whose 12-mers match
  # the reverse complement of that set better than the set itself is flagged.
  if (!is.null(primers) && file.exists(seq_fasta)) {
    sq <- Biostrings::readDNAStringSet(seq_fasta)
    s  <- toupper(as.character(sq))
    m_f <- Biostrings::vmatchPattern(Biostrings::DNAString(primers$fwd), sq,
                                     max.mismatch = floor(0.2 * nchar(primers$fwd)), fixed = TRUE)
    fwd_first <- vapply(Biostrings::startIndex(m_f), function(x) length(x) > 0 && min(x) <= 1, logical(1))
    k <- 12L
    kmers <- function(x) {
      n <- nchar(x) - k + 1L
      if (n < 1L) character() else substring(x, seq_len(n), seq_len(n) + k - 1L)
    }
    f_set <- unique(unlist(lapply(s[fwd_first], kmers)))
    r_set <- as.character(Biostrings::reverseComplement(Biostrings::DNAStringSet(f_set)))
    cand  <- which(!fwd_first)
    if (length(cand) == 0L || length(f_set) == 0L) {
      say("WARN", "strand check skipped: no forward-primer-first records to use as the forward reference")
    } else {
      ks   <- lapply(s[cand], kmers)
      id   <- rep(seq_along(cand), lengths(ks))
      kk   <- unlist(ks)
      n_f  <- tabulate(id[kk %in% f_set], length(cand))
      n_r  <- tabulate(id[kk %in% r_set], length(cand))
      rev_strand <- n_r > n_f & n_r >= 5L
      if (!any(rev_strand)) {
        say("PASS", sprintf("strand: %d primer-trimmed record(s) checked by 12-mer content, none match the reverse strand better", length(cand)))
      } else {
        say("FAIL", sprintf("%d primer-trimmed record(s) look reverse-complemented (12-mers match the reverse strand better): %s",
                            sum(rev_strand), paste(head(sub("[[:space:]].*$", "", names(sq)[cand[rev_strand]]), 6), collapse = ", ")))
      }
    }
  }

  # 10. line endings
  # Reference FASTAs are LF. Windows R's writeXStringSet() writes CRLF, which the
  # laptop Extend workflow did for the 12SV5 and trnL g/h files released as 2026.08;
  # strict FASTA parsers can read the stray CR as part of the sequence or header.
  n_cr <- vapply(c(tax_fasta, seq_fasta), function(p)
    if (file.exists(p)) sum(readBin(p, "raw", file.size(p)) == as.raw(13)) else 0, numeric(1))
  if (all(n_cr == 0)) {
    say("PASS", "line endings: LF only (no carriage returns)")
  } else {
    say("FAIL", sprintf("carriage returns (CRLF line endings) in: %s",
                        paste(basename(names(n_cr)[n_cr > 0]), collapse = ", ")))
  }

  # 11. cross-family identical amplicon cores
  # Two records from different FAMILIES with the same primer-trimmed amplicon make
  # every read of that sequence unassignable below class (the LCA collapses), and one
  # of the two is almost always a mislabelled record. PP081760.1 (labelled Lonicera,
  # actually lettuce-type) went into 2026.08 and 2026.10 unnoticed and broke the main
  # lettuce ASV in a downstream dataset. FAIL when a record that is NEW since the
  # previous build sits in such a group (check it, then list it in
  # data/inputs/omit-accessions.csv); WARN for groups that already existed.
  if (!is.null(primers) && file.exists(seq_fasta)) {
    sq <- Biostrings::readDNAStringSet(seq_fasta)
    if (length(sq) != length(hdr)) {
      say("WARN", "cross-family check skipped: accession and taxonomy FASTAs differ in length")
    } else {
      acc  <- sub("[[:space:]].*$", "", names(sq))
      fam  <- vapply(strsplit(hdr, ";", fixed = TRUE), function(x) if (length(x) >= 5) x[5] else NA_character_, "")
      spp  <- vapply(strsplit(hdr, ";", fixed = TRUE), function(x) if (length(x) >= 7) x[7] else NA_character_, "")
      s    <- as.character(sq)
      lf   <- nchar(primers$fwd); lr <- nchar(primers$rev)
      core <- ifelse(nchar(s) - lf - lr > 30, substr(s, lf + 1, nchar(s) - lr), NA_character_)
      prev_seq <- sub("_taxonomy", "", prev_fasta, fixed = TRUE)
      prev_acc <- if (file.exists(prev_seq)) {
        h <- readLines(prev_seq, warn = FALSE); sub("[[:space:]].*$", "", sub("^>", "", h[startsWith(h, ">")]))
      } else NULL
      is_new <- if (is.null(prev_acc)) rep(FALSE, length(acc)) else !(acc %in% prev_acc)
      grp <- split(seq_along(core), core)
      bad <- Filter(function(ix) length(ix) > 1 && length(unique(stats::na.omit(fam[ix]))) > 1, grp)
      desc <- function(ix) paste0(acc[ix][1], " (", spp[ix][1], ", ", fam[ix][1], ") vs ", paste(unique(fam[ix][-1][fam[ix][-1] != fam[ix][1]]), collapse = "/"))
      if (!length(bad)) {
        say("PASS", sprintf("cross-family: no two families share an identical primer-trimmed amplicon (%d records checked)", sum(!is.na(core))))
      } else {
        newg <- Filter(function(ix) any(is_new[ix]), bad)
        if (length(newg)) {
          say("FAIL", sprintf("%d cross-family identical-amplicon group(s) include a record new since the previous build: %s",
                              length(newg), paste(vapply(head(newg, 4), function(ix) paste(acc[ix][is_new[ix]], collapse = "/"), ""), collapse = ", ")))
        }
        old <- setdiff(names(bad), names(newg))
        if (length(old)) {
          say("WARN", sprintf("%d cross-family identical-amplicon group(s) already existed in the previous build, e.g. %s",
                              length(old), paste(vapply(head(bad[old], 3), desc, ""), collapse = "; ")))
        }
      }
    }
  }

  # 12. common-name file covers the reference
  # assign_common_names() looks an ASV up as a substring of the `asv` column of the common-names
  # file, so a reference amplicon with no row (or whose primer-trimmed core lies in no row) can never
  # get a name. Species added by an extension or a rebuild fall in here until
  # code/Common names.R is run. A FAIL, because the release package includes these files
  # (code/Build zenodo package.R), so a stale or missing file would be published.
  if (!is.null(cn_file) && file.exists(seq_fasta)) {
    if (!file.exists(cn_file)) {
      say("FAIL", sprintf("common names: %s not found - run Rscript \"code/Common names.R\" .", basename(cn_file)))
    } else {
      amp <- unique(as.character(Biostrings::readDNAStringSet(seq_fasta)))
      cn  <- utils::read.csv(cn_file, stringsAsFactors = FALSE, check.names = FALSE, fileEncoding = "UTF-8-BOM")
      miss <- amp[!(amp %in% cn$asv)]
      if (length(miss) && !is.null(primers)) {
        core <- substr(miss, nchar(primers$fwd) + 1, nchar(miss) - nchar(primers$rev))
        miss <- miss[!vapply(core, function(cr) any(grepl(cr, cn$asv, fixed = TRUE)), TRUE)]
      }
      if (!length(miss)) {
        say("PASS", sprintf("common names: all %d distinct amplicons are covered by %s", length(amp), basename(cn_file)))
      } else {
        say("FAIL", sprintf("common names: %d of %d distinct amplicons have no row in %s - run Rscript \"code/Common names.R\" . %s",
                            length(miss), length(amp), basename(cn_file), if (cur_sfx == "") "-" else cur_sfx))
      }
    }
  }

  # 13. indistinguishable-groups table covers the reference
  # code/Indistinguishable groups.R runs before Common names.R, and Common names.R flags names against its
  # species_groups table. A species added by a rebuild or extension is missing from a stale table, so its
  # names would go unchecked and the table in the release package would be wrong. A FAIL, like check 12.
  # The groups script does not analyse species with no binomial or with a primer-trimmed core under 25 bp
  # (MINCORE in that script, keep the two equal), so those are not expected in the table.
  if (!is.null(groups_file) && !is.null(primers) && file.exists(seq_fasta)) {
    GROUPS_MINCORE <- 25
    if (!file.exists(groups_file)) {
      say("FAIL", sprintf("groups: %s not found - run Rscript \"code/Indistinguishable groups.R\" . %s", basename(groups_file), if (cur_sfx == "") "-" else cur_sfx))
    } else {
      sq  <- as.character(Biostrings::readDNAStringSet(seq_fasta))
      spp <- vapply(strsplit(hdr, ";", fixed = TRUE), function(x) if (length(x) >= 7) x[7] else NA_character_, "")
      if (length(sq) != length(spp)) {
        say("WARN", sprintf("groups: %d sequences but %d taxonomy headers - coverage not checked", length(sq), length(spp)))
      } else {
        core_len <- nchar(sq) - nchar(primers$fwd) - nchar(primers$rev)
        expected <- unique(spp[!is.na(spp) & spp != "NA" & grepl(" ", spp) & !grepl("synthetic", spp) & core_len >= GROUPS_MINCORE])
        gt   <- utils::read.csv(groups_file, stringsAsFactors = FALSE, check.names = FALSE, fileEncoding = "UTF-8-BOM")
        miss <- setdiff(expected, gt$species[gt$marker == groups_marker])
        if (!length(miss)) {
          say("PASS", sprintf("groups: all %d analysable species are in %s", length(expected), basename(groups_file)))
        } else {
          say("FAIL", sprintf("groups: %d of %d analysable species are not in %s (e.g. %s) - run Rscript \"code/Indistinguishable groups.R\" . %s",
                              length(miss), length(expected), basename(groups_file), paste(head(miss, 3), collapse = ", "), if (cur_sfx == "") "-" else cur_sfx))
        }
      }
    }
  }

  # 14. every named row also has a broad name
  # common_name is the fine-grained name and common_name_broad the broad one used for plotting. A file with no
  # common_name_broad column is an old-format file (FAIL: assign_common_names() would have nothing broad to add).
  # A row with a common_name and no common_name_broad is still waiting for a broad name, listed in
  # review/<marker>_rows_needing_common_name_broad.csv (WARN: the release can go out, but those rows plot unbroadened).
  if (!is.null(cn_file) && file.exists(cn_file)) {
    cn <- utils::read.csv(cn_file, stringsAsFactors = FALSE, check.names = FALSE, fileEncoding = "UTF-8-BOM", na.strings = character())
    if (!("common_name_broad" %in% names(cn))) {
      say("FAIL", sprintf("common names: %s has no common_name_broad column - run Rscript \"code/Common names.R\" . %s", basename(cn_file), if (cur_sfx == "") "-" else cur_sfx))
    } else {
      nogen <- sum(cn$common_name != "" & cn$common_name_broad == "")
      if (!nogen) {
        say("PASS", sprintf("common names: every named row in %s has a common_name_broad", basename(cn_file)))
      } else {
        say("WARN", sprintf("common names: %d of %d named rows in %s have no common_name_broad (see review/%s_rows_needing_common_name_broad.csv)",
                            nogen, sum(cn$common_name != ""), basename(cn_file), sub(" common names.csv$", "", basename(cn_file))))
      }
    }
  }
}

# ---- controls.csv sanity ----------------------------------------------------
ctl_path <- file.path(inputs, "controls.csv")
ctl <- if (file.exists(ctl_path)) read.csv(ctl_path, stringsAsFactors = FALSE) else NULL
if (is.null(ctl)) say("WARN", "data/inputs/controls.csv not found - cannot verify controls by definition")

# ---- food list + documented exceptions (for the coverage ratchet) -----------
# marker names differ between the gate ("12S") and the input files ("12SV5").
marker_key <- function(m) if (m == "12S") "12SV5" else m
food_path  <- file.path(inputs, "human-foods.csv")
food_df    <- if (file.exists(food_path)) read.csv(food_path, stringsAsFactors = FALSE) else NULL
food_all   <- if (is.null(food_df)) NULL else unique(trimws(food_df$scientific_name))
# build_name: the name(s) under which the build holds a food-list entry's sequences
# when NCBI files them under a different (synonym / merged) taxon. A food-list
# entry counts as present if its scientific_name OR any build_name is in the build.
food_syn   <- if (is.null(food_df) || !"build_name" %in% names(food_df)) list() else {
  ok <- !is.na(food_df$build_name) & nzchar(trimws(food_df$build_name))
  setNames(lapply(strsplit(food_df$build_name[ok], ",", fixed = TRUE), trimws),
           trimws(food_df$scientific_name[ok]))
}
ka_path    <- file.path(inputs, "known-absent-species.csv")
known_absent <- if (file.exists(ka_path)) read.csv(ka_path, stringsAsFactors = FALSE) else NULL
if (!is.null(known_absent)) stopifnot(all(c("marker", "species", "reason") %in% names(known_absent)))

ctl_labels <- function(mk) if (is.null(ctl)) character(0) else ctl$label[ctl$marker == mk]

cat("========================================================\n")
cat("  FoodSeq reference build QC\n")
cat("  repo:", repo_dir, "\n")
cat(sprintf("  current build: '%s'  |  compared against: '%s'\n",
            if (cur_sfx == "") "(date-less files)" else cur_sfx,
            if (prev_sfx == "") "(date-less files)" else prev_sfx))
cat("========================================================\n")

if ("trnL" %in% markers) check_marker(
  "trnL",
  tax_fasta     = file.path(d2, "trnL", paste0("trnLGH_taxonomy", cur_sfx, ".fasta")),
  seq_fasta     = file.path(d2, "trnL", paste0("trnLGH", cur_sfx, ".fasta")),
  prev_fasta    = in_archive(file.path(d2, "trnL", paste0("trnLGH_taxonomy", prev_sfx, ".fasta"))),
  fail_controls = unique(c(ctl_labels("trnL"), "synthetic trnL ASV")),
  warn_controls = c("Ilex paraguariensis", "Trifolium pratense"),
  staples       = STAPLES$trnL, n_fields = 10L,
  primers       = list(fwd = "GGGCAATCCTGAGCCAA", rev = "CCATTGAGTCTCTGCACCTATC"),
  cn_file       = file.path(repo_dir, "data", "outputs", "common-names", "trnL common names.csv"),
  groups_file   = file.path(repo_dir, "data", "outputs", "indistinguishable-groups", paste0("species_groups", cur_sfx, ".csv")), groups_marker = "trnL g/h",
  legacy_fasta  = file.path(d2, "archive", "dateless", "trnLGH_taxonomy.fasta")
)

# trnLCD previous-build baseline: fall back to Ashish Subramanian's 2025
# compilation (built outside this pipeline, ~90% of g/h taxa via annotation-
# based extraction) when no pipeline-built previous version exists. Expect the
# first primer-based build to show a large species-dropped WARN against it —
# that documents the known coverage cost of the find_primer_pair method.
prev_cd <- in_archive(file.path(d2, "trnLCD", paste0("trnLCD_taxonomy", prev_sfx, ".fasta")))
if (!file.exists(prev_cd))
  prev_cd <- file.path(d2, "miscellaneous", "trnLCD_taxonomy.fasta")

if ("trnLCD" %in% markers) check_marker(
  "trnLCD",
  tax_fasta     = file.path(d2, "trnLCD", paste0("trnLCD_taxonomy", cur_sfx, ".fasta")),
  seq_fasta     = file.path(d2, "trnLCD", paste0("trnLCD", cur_sfx, ".fasta")),
  prev_fasta    = prev_cd,
  fail_controls = ctl_labels("trnLCD"),   # none defined yet; auto-promotes when added
  warn_controls = character(0),
  staples       = STAPLES$trnLCD, n_fields = 10L,
  optional      = TRUE
)

if ("12S" %in% markers) check_marker(
  "12S",
  tax_fasta     = file.path(d2, "12Sv5", paste0("12Sv5_taxonomy", cur_sfx, ".fasta")),
  seq_fasta     = file.path(d2, "12Sv5", paste0("12Sv5", cur_sfx, ".fasta")),
  prev_fasta    = in_archive(file.path(d2, "12Sv5", paste0("12Sv5_taxonomy", prev_sfx, ".fasta"))),
  # Rhacodactylus leachianus is now in controls.csv (real-lineage control), so
  # ctl_labels() promotes it to a hard FAIL automatically.
  fail_controls = unique(c(ctl_labels("12SV5"), "synthetic 12S ASV")),
  # Correlophus ciliatus is named in the wet-lab protocol's control vector but
  # production data (2025 megaphyloseq, 385M reads) shows it was never actually
  # spiked — all gecko reads are one R. leachianus template — and it has never
  # had a record in any reference version. WARN-only until the lab removes it
  # from control.12S in Pipeline-to-Phyloseq.Rmd (or starts using it).
  warn_controls = c("Dromaius novaehollandiae", "Correlophus ciliatus"),
  staples       = STAPLES$`12S`, n_fields = 8L,
  primers       = list(fwd = "TAGAACAGGCTCCTCTAG", rev = "TTAGATACCCCACTATGC"),
  cn_file       = file.path(repo_dir, "data", "outputs", "common-names", "12S common names.csv"),
  groups_file   = file.path(repo_dir, "data", "outputs", "indistinguishable-groups", paste0("species_groups", cur_sfx, ".csv")), groups_marker = "12SV5",
  legacy_fasta  = file.path(d2, "archive", "dateless", "12Sv5_taxonomy.fasta")
)

cat("\n========================================================\n")
cat(sprintf("  RESULT: %d FAIL, %d WARN\n", n_fail, n_warn))
cat("========================================================\n")
if (n_fail > 0) {
  cat("Build did NOT pass QC. Do not ship this reference until FAILs are resolved.\n")
  quit(status = 1)
} else {
  cat("All hard checks passed. Review any WARNs before shipping.\n")
  quit(status = 0)
}
