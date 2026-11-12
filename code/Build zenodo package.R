## Assemble the Zenodo upload folder for a release.
##
##   Rscript "code/Build zenodo package.R" . 2026.12 "../zenodo-upload-v2026.12"
##   Rscript "code/Build zenodo package.R" . 2026.12 "../zenodo-upload-v2026.12" --commit=abc1234
##
## Arguments: repo directory, version (the files are named _v<version>), output folder (must not exist),
## and optionally --commit=<hash> to fill the commit placeholders in the README.
##
## What goes in (this is the "release package"; nothing else in the repository is part of it):
##   dada2-compatible/{trnL,12Sv5,trnLCD}/   the FASTA pairs
##   qiime2-compatible/{trnL,12Sv5,trnLCD}/  the sequence FASTAs and taxonomy TSVs
##   inputs/                                 human-foods.csv, controls.csv, omit-accessions.csv
##   common-names/                           the two common-name CSVs and their README
##   indistinguishable-groups/               the three tables for this version and the README
##   README.md                               zenodo/README_v<version>.md, with the commit hash filled in
##   SHA256SUMS.txt                          every file above except README.md and itself
## The common-name review lists, the coverage lists and the code are in the GitHub repository only.
##
## It does not decide whether the common-name files are current: run the QC gate first (check 12 fails if not).

args <- commandArgs(trailingOnly = TRUE)
REPO <- normalizePath(if (length(args) >= 1) args[1] else ".", mustWork = TRUE)
VER  <- if (length(args) >= 2) args[2] else stop("give the version, e.g. 2026.12")
OUT  <- if (length(args) >= 3) args[3] else stop("give the output folder")
commit <- sub("^--commit=", "", args[grepl("^--commit=", args)])
if (dir.exists(OUT)) stop("output folder exists: ", OUT)
dir.create(OUT, recursive = TRUE); OUT <- normalizePath(OUT)
tag <- paste0("_v", VER)

cp <- function(from, to) { dir.create(dirname(to), recursive = TRUE, showWarnings = FALSE); stopifnot(file.copy(from, to)) }
rd <- function(p) { x <- readBin(p, "raw", file.size(p)); s <- rawToChar(x); Encoding(s) <- "UTF-8"; s }
wr <- function(p, s) { dir.create(dirname(p), recursive = TRUE, showWarnings = FALSE); writeBin(charToRaw(enc2utf8(s)), p) }

## 1. the databases
for (m in c("trnL", "12Sv5", "trnLCD")) for (root in c("dada2-compatible", "qiime2-compatible")) {
  src <- file.path(REPO, "data", "outputs", root, m)
  f <- list.files(src, pattern = paste0(gsub(".", "\\.", tag, fixed = TRUE), "\\.(fasta|tsv)$"))
  if (length(f) != 2) stop(m, " ", root, ": expected 2 files for ", tag, ", found ", length(f))
  for (x in f) cp(file.path(src, x), file.path(OUT, root, m, x))
}
## 2. inputs
for (x in c("human-foods.csv", "controls.csv", "omit-accessions.csv")) cp(file.path(REPO, "data", "inputs", x), file.path(OUT, "inputs", x))
## 3. common names
cn <- file.path(REPO, "data", "outputs", "common-names")
for (x in c("trnL common names.csv", "12S common names.csv")) cp(file.path(cn, x), file.path(OUT, "common-names", x))
## 4. indistinguishable groups
ig <- file.path(REPO, "data", "outputs", "indistinguishable-groups")
f <- list.files(ig, pattern = paste0(gsub(".", "\\.", tag, fixed = TRUE), "\\.csv$")); if (length(f) != 3) stop("expected 3 group tables for ", tag, ", found ", length(f))
for (x in f) cp(file.path(ig, x), file.path(OUT, "indistinguishable-groups", x))
## the two sub-READMEs: relative links into the repository do not work in the archive
fix_links <- function(s) gsub("\\[([^]]+)\\]\\(\\.\\./\\.\\./\\.\\./[^)]+\\)", "\\1 (in the GitHub repository)", s)
s <- fix_links(rd(file.path(cn, "README.md")))
s <- sub("\n", "\n\n> In this archive only the two CSV files are included. The `review/` lists mentioned below, and the scripts, are in the GitHub repository (LAD-LAB/food-dbs).\n", s, fixed = TRUE)
wr(file.path(OUT, "common-names", "README.md"), s)
wr(file.path(OUT, "indistinguishable-groups", "README.md"), fix_links(rd(file.path(ig, "README.md"))))
## 5. README
rm <- file.path(REPO, "zenodo", paste0("README_v", VER, ".md")); if (!file.exists(rm)) stop("missing ", rm)
s <- rd(rm)
if (length(commit)) s <- gsub(paste0("`[commit hash — fill in after the release-", VER, " branch is merged]`"), paste0("`", commit, "`"), s, fixed = TRUE)
wr(file.path(OUT, "README.md"), s)
if (!length(commit)) message("NOTE: README still has the commit-hash placeholder; rerun with --commit=<hash> after the branch is merged.")
## 6. checksums
files <- setdiff(list.files(OUT, recursive = TRUE), c("README.md", "SHA256SUMS.txt"))
h <- if (exists("sha256sum", asNamespace("tools"))) unname(tools::sha256sum(file.path(OUT, files))) else
  vapply(file.path(OUT, files), function(p) sub(" .*$", "", system2("sha256sum", shQuote(p), stdout = TRUE)), "")
wr(file.path(OUT, "SHA256SUMS.txt"), paste0(paste0(h, " *", files, collapse = "\n"), "\n"))
cat(length(files), "files checksummed;", length(list.files(OUT, recursive = TRUE)), "files in", OUT, "\n")
