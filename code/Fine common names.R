## Give single-species 12S rows their own common name where the curated one covers several species.
##
##   Rscript "code/Fine common names.R" .              # look up, apply, write
##   Rscript "code/Fine common names.R" . --dry        # print what would happen, write nothing
##   Rscript "code/Fine common names.R" . --offline    # use the saved GBIF answers only
##
## Run AFTER code/Common names.R (foodseq_reference_pipeline.Rmd and Extend reference.Rmd do) and before
## the QC gate. 12S only. It works on data/outputs/common-names/"12S common names.csv".
##
## Which rows: one species, name_source "curated", and a common_name that also names other species (in
## common_name or common_name_broad), such as "grouper". Rows of several species are left alone.
##
## What happens: the species' English names are looked up on GBIF. A high or medium confidence name goes
## into common_name, the old name stays in common_name_broad, and name_source becomes "sourced from GBIF".
## Not applied: low confidence, no usable name, and mammals, birds, reptiles and amphibians (where a food
## or domestic name such as "pork" may be intended).
##
## Second sources: for every species NOT given a name (low confidence, no GBIF name, not a fish), FishBase
## (fish only) and ITIS are looked up too, and the sheet gets their names, links, a recommended_name and
## what it rests on. These recommendations are NEVER applied by the script: copy the one you want into
## your_decision. GBIF takes some of its names from ITIS, so "GBIF and ITIS agree" may be one record twice.
##
## To overrule it, write a name in the your_decision column of review/12S_fine_names_gbif.csv and run
## again: the name is put on that species' single-species rows as "curated", and the species is not looked
## up again. To keep the broad name, write the broad name there.
##
## Answers are saved in data/inputs/gbif-vernacular-names.csv and fishbase-itis-names.csv, so a rerun gives
## the same result and only new species need the network. Delete a species' lines there to look it up again.

suppressMessages({ library(readr); library(dplyr) })
args    <- commandArgs(trailingOnly = TRUE)
REPO    <- if (length(args) >= 1 && !startsWith(args[1], "--")) args[1] else "."
DRY     <- "--dry" %in% args
OFFLINE <- "--offline" %in% args
setwd(REPO)

OUT    <- file.path("data", "outputs", "common-names")
FILE   <- file.path(OUT, "12S common names.csv")
SHEET  <- file.path(OUT, "review", "12S_fine_names_gbif.csv")
CACHE  <- file.path("data", "inputs", "gbif-vernacular-names.csv")
CACHE2 <- file.path("data", "inputs", "fishbase-itis-names.csv")
APPLY_CONFIDENCE <- c("high", "medium")
NOT_FISH <- c("Mammalia", "Aves", "Reptilia", "Squamata", "Testudines", "Crocodylia", "Amphibia")
BANNED   <- c("animal", "animals", "chordate", "chordates", "fish", "fishes", "vertebrates", "bony fishes")

read_chr <- function(p) read_csv(p, show_col_types = FALSE, na = character(), name_repair = "minimal",
                                 col_types = cols(.default = col_character()), locale = locale(encoding = "UTF-8"))
## LF line endings, as the other common-name files
write_lf <- function(x, p, bom = FALSE, na = "") {
  tmp <- tempfile(); write_csv(x, tmp, na = na)
  b <- readBin(tmp, "raw", file.size(tmp)); b <- b[b != as.raw(13)]
  if (bom) b <- c(as.raw(c(0xef, 0xbb, 0xbf)), b)          # so Excel reads the accents
  writeBin(b, p)
}

res <- read_chr(FILE)
first_blank <- names(res)[1] == ""
if (first_blank) names(res)[1] <- "row"
stopifnot(all(c("taxon", "common_name", "common_name_broad", "name_source", "family") %in% names(res)))
single <- res$taxon != "" & res$taxon != "NA" & !grepl("; ", res$taxon, fixed = TRUE)

sheet_cols <- c("taxon", "family", "rows", "common_name_before", "proposed_common_name", "confidence",
                "status", "alternatives", "notes", "fishbase_name", "fishbase_url", "itis_name", "itis_url",
                "recommended_name", "recommended_basis", "your_decision")
sheet <- if (file.exists(SHEET)) read_chr(SHEET) else
  as_tibble(setNames(rep(list(character(0)), length(sheet_cols)), sheet_cols))
names(sheet)[1] <- sub("^\ufeff", "", names(sheet)[1])
for (cl in setdiff(sheet_cols, names(sheet))) sheet[[cl]] <- rep("", nrow(sheet))
sheet <- sheet[, sheet_cols]

## ---- 1. decisions written in the sheet --------------------------------------------------------------
decided <- sheet |> filter(trimws(your_decision) != "")
n_decided <- 0L
for (t in unique(decided$taxon)) {
  d <- unique(trimws(decided$your_decision[decided$taxon == t]))
  if (length(d) > 1) { warning("two different decisions for ", t, " - none applied", call. = FALSE); next }
  i <- which(single & res$taxon == t)
  change <- i[res$common_name[i] != d]
  empty_broad <- change[res$common_name_broad[change] == ""]
  res$common_name_broad[empty_broad] <- d
  res$common_name[change] <- d
  res$name_source[change] <- "curated"
  n_decided <- n_decided + length(change)
  sheet$status[sheet$taxon == t] <- "your decision applied"
}

## ---- 2. rows to look up -----------------------------------------------------------------------------
binom <- function(x) vapply(strsplit(x, " ", fixed = TRUE), function(w) paste(head(w, 2), collapse = " "), "")
parts <- strsplit(res$taxon, "; ", fixed = TRUE)
long  <- data.frame(name = c(rep(res$common_name, lengths(parts)), rep(res$common_name_broad, lengths(parts))),
                    species = rep(binom(unlist(parts)), 2))
long  <- unique(long[long$name != "" & !(long$species %in% c("", "NA")), ])
shared <- names(which(table(long$name) > 1))
target <- which(single & res$name_source == "curated" & res$common_name %in% shared & !(res$taxon %in% decided$taxon))

## ---- 3. GBIF answers, saved ones first --------------------------------------------------------------
cache <- if (file.exists(CACHE)) read_chr(CACHE) else
  tibble(taxon = character(), match_type = character(), matched_name = character(), class = character(),
         vernacular_name = character(), source = character(), preferred = character(), retrieved = character())

get_json <- function(url) {
  for (i in 1:3) {
    x <- tryCatch(jsonlite::fromJSON(url, simplifyVector = FALSE), error = function(e) NULL)
    if (!is.null(x)) return(x)
    Sys.sleep(i)
  }
  NULL
}
or_blank <- function(x) if (is.null(x)) "" else as.character(x)
lookup <- function(t) {
  m <- get_json(paste0("https://api.gbif.org/v1/species/match?kingdom=Animalia&name=", utils::URLencode(t, reserved = TRUE)))
  if (is.null(m)) return(NULL)
  base <- tibble(taxon = t, match_type = or_blank(m$matchType), matched_name = or_blank(m$scientificName),
                 class = or_blank(m$class), vernacular_name = "", source = "", preferred = "",
                 retrieved = format(Sys.Date()))
  ## a HIGHERRANK match is a genus or the whole kingdom: its names are not this species' names
  if (!(base$match_type %in% c("EXACT", "FUZZY")) || is.null(m$usageKey)) return(base)
  v <- get_json(sprintf("https://api.gbif.org/v1/species/%s/vernacularNames?limit=300", m$usageKey))
  if (is.null(v)) return(NULL)                                   # a failed call is not saved
  eng <- Filter(function(x) identical(x$language, "eng"), v$results)
  if (!length(eng)) return(base)
  bind_rows(lapply(eng, function(x) mutate(base, vernacular_name = or_blank(x$vernacularName),
                                           source = or_blank(x$source), preferred = or_blank(x$preferred))))
}
need <- setdiff(unique(res$taxon[target]), cache$taxon)
failed <- character(0)
if (length(need) && !OFFLINE) {
  message("looking up ", length(need), " species on GBIF")
  got <- lapply(need, lookup)
  failed <- need[vapply(got, is.null, TRUE)]
  cache <- bind_rows(cache, got)
} else failed <- need
if (length(failed))
  warning(length(failed), " species not looked up (", if (OFFLINE) "--offline" else "GBIF did not answer",
          "); their rows are unchanged. Run again with a network connection.", call. = FALSE)

## ---- 4. choose a name -------------------------------------------------------------------------------
pick <- function(t, broad) {
  x <- cache[cache$taxon == t, ]
  none <- function(why) list(name = "", conf = "none", alt = "", note = why)
  k <- tolower(trimws(gsub("[[:space:]]+", " ", x$vernacular_name)))
  if (!any(k != "")) return(none("no English name on GBIF"))
  ok <- grepl("^[a-z][a-z' .-]*$", k, perl = TRUE) & k != broad & !(k %in% BANNED)
  if (!any(ok)) return(none("only the broad name or unusable names"))
  x <- x[ok, ]; k <- k[ok]
  u <- unique(k)
  nsrc <- vapply(u, function(n) length(unique(x$source[k == n])), 1L)
  pref <- vapply(u, function(n) 3 * sum(tolower(x$preferred[k == n]) == "true"), 1)
  bw <- tail(strsplit(broad, " ", fixed = TRUE)[[1]], 1)
  family_word <- vapply(u, function(n) bw %in% strsplit(gsub("-", " ", n), " +")[[1]] || endsWith(n, bw), TRUE)
  score <- nsrc + pref + 2 * family_word - 2 * (!grepl(" ", u) & nchar(u) <= 4 & pref == 0)
  o <- order(-score, nchar(u), u, method = "radix")
  best <- o[1]
  exact <- x$match_type[1] == "EXACT"
  conf <- if (exact && (pref[best] > 0 || nsrc[best] >= 3)) "high" else if (exact && nsrc[best] >= 2) "medium" else "low"
  list(name = u[best], conf = conf, alt = paste(u[head(o[-1], 5)], collapse = " | "),
       note = if (exact) "" else paste0("GBIF match type ", x$match_type[1], " -> ", x$matched_name[1]))
}

## ---- 5. apply and record ----------------------------------------------------------------------------
target <- target[!(res$taxon[target] %in% failed)]
groups <- split(target, paste(res$taxon[target], res$common_name[target], sep = "\r"))
new_entries <- bind_rows(lapply(groups, function(i) {
  t <- res$taxon[i[1]]; before <- res$common_name[i[1]]
  p <- pick(t, before)
  cls <- cache$class[cache$taxon == t][1]
  status <- if (cls %in% NOT_FISH) "review: not a fish (a food or domestic name may be intended)" else
    if (p$conf %in% APPLY_CONFIDENCE) "applied" else
    if (p$conf == "none") "kept broad name (no GBIF name)" else "kept broad name (low confidence)"
  tibble(taxon = t, family = res$family[i[1]], rows = as.character(length(i)), common_name_before = before,
         proposed_common_name = p$name, confidence = p$conf, status = status, alternatives = p$alt,
         notes = p$note, fishbase_name = "", fishbase_url = "", itis_name = "", itis_url = "",
         recommended_name = "", recommended_basis = "", your_decision = "")
}))
n_applied <- 0L
if (nrow(new_entries)) for (j in which(new_entries$status == "applied")) {
  e <- new_entries[j, ]
  i <- target[res$taxon[target] == e$taxon & res$common_name[target] == e$common_name_before]
  empty_broad <- i[res$common_name_broad[i] == ""]
  res$common_name_broad[empty_broad] <- e$common_name_before
  res$common_name[i] <- e$proposed_common_name
  res$name_source[i] <- "sourced from GBIF"
  n_applied <- n_applied + length(i)
}

## the sheet accumulates: earlier entries stay, a species looked at again is updated (decisions are kept)
if (nrow(new_entries)) {
  key <- function(x) paste(x$taxon, x$common_name_before, sep = "\r")
  sheet <- bind_rows(sheet[!(key(sheet) %in% key(new_entries)), sheet_cols], new_entries[, sheet_cols])
}
## ---- 6. second sources for the species left without a name --------------------------------------------
cache2 <- if (file.exists(CACHE2)) read_chr(CACHE2) else
  tibble(taxon = character(), source = character(), listed_as = character(), vernacular_name = character(),
         url = character(), retrieved = character())

get_text <- function(url) {
  for (i in 1:3) {
    x <- tryCatch(suppressWarnings({
      con <- base::url(url, headers = c("User-Agent" = "name-lookup-script/1.0"))
      txt <- paste(readLines(con, warn = FALSE), collapse = "\n"); close(con); txt
    }), error = function(e) NULL)
    if (!is.null(x)) { if (!validUTF8(x)) x <- iconv(x, "latin1", "UTF-8"); Encoding(x) <- "UTF-8"; return(x) }
    Sys.sleep(i)
  }
  NULL
}
second_row <- function(t, src, listed = "", name = "", url = "")
  tibble(taxon = t, source = src, listed_as = listed, vernacular_name = name, url = url, retrieved = format(Sys.Date()))

## FishBase: the species page's keywords are "scientific name, English name, ..., family name, uses"
lookup_fishbase <- function(t) {
  u <- paste0("https://www.fishbase.se/summary/", gsub(" ", "-", binom(t)), ".html")
  h <- get_text(u)
  if (is.null(h)) return(NULL)                                   # a failed call is not saved
  Sys.sleep(1)
  kw <- regmatches(h, regexec("<meta name='keywords' content=\"([^\"]*)\"", h))[[1]]
  if (length(kw) < 2) return(second_row(t, "FishBase"))
  k <- trimws(strsplit(kw[2], ",", fixed = TRUE)[[1]])
  if (length(k) < 2 || k[2] == "") return(second_row(t, "FishBase"))
  second_row(t, "FishBase", k[1], k[2], u)
}
lookup_itis <- function(t) {
  api <- "https://www.itis.gov/ITISWebService/jsonservice/"
  parse <- function(x) if (is.null(x)) NULL else tryCatch(jsonlite::fromJSON(x, simplifyVector = FALSE), error = function(e) NULL)
  d <- parse(get_text(paste0(api, "searchByScientificName?srchKey=", utils::URLencode(t, reserved = TRUE))))
  if (is.null(d)) return(NULL)
  hit <- Filter(function(x) !is.null(x$combinedName) && tolower(x$combinedName) == tolower(t), d$scientificNames)
  if (!length(hit)) return(second_row(t, "ITIS"))
  tsn <- hit[[1]]$tsn
  v <- parse(get_text(paste0(api, "getCommonNamesFromTSN?tsn=", tsn)))
  if (is.null(v)) return(NULL)
  eng <- unlist(lapply(Filter(function(x) identical(x$language, "English"), v$commonNames), function(x) x$commonName))
  if (!length(eng)) return(second_row(t, "ITIS"))
  u <- paste0("https://www.itis.gov/servlet/SingleRpt/SingleRpt?search_topic=TSN&search_value=", tsn)
  bind_rows(lapply(eng, function(n) second_row(t, "ITIS", t, n, u)))
}

open_rows <- which(grepl("^(kept|review)", sheet$status) & trimws(sheet$your_decision) == "")
unnamed_taxon <- grepl(" x | sp\\.| cf\\.| aff\\.", sheet$taxon)      # hybrids and unidentified: nothing to look up
looked <- 0L; failed2 <- character(0)
for (t in unique(sheet$taxon[open_rows][!unnamed_taxon[open_rows]])) {
  cls <- cache$class[cache$taxon == t][1]
  for (src in c(if (!(cls %in% NOT_FISH)) "FishBase", "ITIS")) {
    if (any(cache2$taxon == t & cache2$source == src)) next
    got <- if (OFFLINE) NULL else if (src == "FishBase") lookup_fishbase(t) else lookup_itis(t)
    if (is.null(got)) failed2 <- c(failed2, t) else { cache2 <- bind_rows(cache2, got); looked <- looked + 1L }
  }
}
if (length(failed2))
  warning(length(unique(failed2)), " species not checked in FishBase/ITIS (", if (OFFLINE) "--offline" else "no answer",
          "); run again with a network connection.", call. = FALSE)

key_of <- function(x) gsub("[^a-z]", "", tolower(x))
for (j in open_rows) {
  x  <- cache2[cache2$taxon == sheet$taxon[j] & cache2$vernacular_name != "", ]
  fb <- x[x$source == "FishBase", ]; it <- x[x$source == "ITIS", ]
  gb <- sheet$proposed_common_name[j]
  in_fb <- gb != "" && key_of(gb) %in% key_of(fb$vernacular_name)
  in_it <- gb != "" && key_of(gb) %in% key_of(it$vernacular_name)
  both  <- fb$vernacular_name[key_of(fb$vernacular_name) %in% key_of(it$vernacular_name)]
  rec <- ""; basis <- "no second source"
  if (in_fb) { rec <- fb$vernacular_name[1]; basis <- if (in_it) "GBIF, FishBase and ITIS agree" else "GBIF and FishBase agree"
  } else if (length(both)) { rec <- both[1]; basis <- "FishBase and ITIS agree"
  } else if (in_it) { rec <- gb; basis <- "GBIF and ITIS agree"
  } else if (nrow(fb)) { rec <- fb$vernacular_name[1]; basis <- "FishBase only"
  } else if (nrow(it)) { rec <- it$vernacular_name[1]; basis <- "ITIS only" }
  if (rec != "" && key_of(rec) == key_of(sheet$common_name_before[j])) basis <- paste0(basis, "; same as the current name")
  if (nrow(fb) && !(tolower(fb$listed_as[1]) %in% tolower(c(sheet$taxon[j], binom(sheet$taxon[j])))))
    basis <- paste0(basis, "; FishBase lists it as ", fb$listed_as[1])
  sheet$fishbase_name[j]     <- paste(unique(fb$vernacular_name), collapse = " | ")
  sheet$fishbase_url[j]      <- if (nrow(fb)) fb$url[1] else ""
  sheet$itis_name[j]         <- paste(unique(it$vernacular_name), collapse = " | ")
  sheet$itis_url[j]          <- if (nrow(it)) it$url[1] else ""
  sheet$recommended_name[j]  <- tolower(rec)
  sheet$recommended_basis[j] <- basis
}
sheet <- sheet[order(sheet$status == "applied", sheet$status, sheet$taxon, method = "radix"), ]

cat(sprintf("12S fine names: %d rows considered, %d given a GBIF name, %d changed by your_decision\n",
            length(target), n_applied, n_decided))
if (nrow(new_entries)) print(table(new_entries$status))
if (length(open_rows)) { cat("second sources for the species left without a name:\n"); print(table(sheet$recommended_basis[grepl("^(kept|review)", sheet$status) & trimws(sheet$your_decision) == ""])) }

if (!DRY) {
  if (first_blank) names(res)[1] <- ""
  if (n_applied + n_decided > 0) {
    tmp <- tempfile(); out <- res; names(out)[1] <- "row"; write_csv(out, tmp, na = "NA")
    b <- readLines(tmp, warn = FALSE, encoding = "UTF-8"); b[1] <- sub("^row,", ",", b[1])
    con <- file(FILE, "wb"); writeLines(enc2utf8(b), con, sep = "\n", useBytes = TRUE); close(con)
  }
  if (length(need) && !OFFLINE) write_lf(cache[order(cache$taxon, method = "radix"), ], CACHE)
  if (looked > 0) write_lf(cache2[order(cache2$taxon, cache2$source, method = "radix"), ], CACHE2)
  if (nrow(sheet))
    tryCatch(write_lf(sheet, SHEET, bom = TRUE),
             error = function(e) warning("could not write ", SHEET, " (open in another program?) - close it and run again", call. = FALSE))
  cat("written\n")
}
