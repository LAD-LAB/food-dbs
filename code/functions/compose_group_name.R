# Name for a set of species that cannot be told apart (they share an amplicon), built from
# their common names. Used by code/Common names.R (the conventional_name of a row whose
# species have no curated name) and code/Indistinguishable groups.R (group_common_name),
# so both give the same name for the same species.
#
#   compose_group_name(common_names, taxon, rank = NULL, max_names = 6)
#
# common_names  one common name per species (NA or "" where it has none)
# taxon, rank   the lowest taxon the species share, used for the "and other <taxon>" tail
#               and for the label returned when no species has a name
# max_names     how many names to list before shortening
#
# Returns c(name =, basis =). The rule, in order:
#   1. no species has a common name          -> the taxon label, e.g. "Clupeidae (family)"
#   2. all the named species give one name
#      (ignoring case and a plural s)        -> that name
#   3. at least 90% of named species end in the
#      same word ("bluefin tuna", "albacore tuna") -> that word ("tuna")
#   4. otherwise the distinct names, most species first, then shorter (more general) names, then alphabetical, up to
#      max_names, e.g. "shad, alewife, herring, menhaden, and american shad". Longer lists are
#      cut to max_names and end ", and other <taxon>".
# Species without a common name are not mentioned, so the name can under-describe the set.
compose_group_name <- function(common_names, taxon, rank = NULL, max_names = 6) {
  label <- if (is.null(rank) || is.na(rank)) taxon else paste0(taxon, " (", rank, ")")
  nm <- trimws(as.character(common_names))
  nm <- nm[!is.na(nm) & nzchar(nm) & nm != "NA"]
  if (!length(nm)) return(c(name = label, basis = "taxon label (no common names)"))

  sing <- function(w) {
    w <- tolower(trimws(w))
    if (grepl("sses$", w)) sub("sses$", "ss", w)
    else if (grepl("(sh|ch|x)es$", w)) sub("es$", "", w)
    else if (grepl("ies$", w) && !grepl("[aeiou]ies$", w)) sub("ies$", "y", w)
    else if (grepl("ves$", w)) sub("ves$", "f", w)
    else if (grepl("s$", w) && !grepl("(ss|us)$", w)) sub("s$", "", w)
    else w
  }
  key  <- vapply(nm, sing, "", USE.NAMES = FALSE)
  uk   <- unique(key)
  if (length(uk) == 1) return(c(name = nm[1], basis = if (length(nm) == 1) "only one species has a common name" else "all named species share one common name"))

  head <- vapply(nm, function(x) sing(sub("^.*[ -]", "", x)), "", USE.NAMES = FALSE)
  th <- sort(table(head), decreasing = TRUE); share <- as.integer(th[1]) / length(nm)
  if (share >= 0.9) return(c(name = names(th)[1], basis = sprintf("shared last word of the common names (%d%% of named species)", round(100 * share))))

  cnt   <- table(key)[uk]                                         # species carrying each distinct name
  first <- nm[match(uk, key)]                                     # the spelling of its first occurrence
  first <- first[order(-as.integer(cnt), nchar(first), tolower(first))]   # most species, then the more general (shorter) name
  join <- function(x, tail = NULL) {
    if (!is.null(tail)) return(paste0(paste(x, collapse = ", "), ", and other ", tail))
    if (length(x) == 1) x else if (length(x) == 2) paste(x, collapse = " and ") else paste0(paste(x[-length(x)], collapse = ", "), ", and ", x[length(x)])
  }
  if (length(first) <= max_names) c(name = join(first), basis = sprintf("composed from the members' common names (%d names)", length(first)))
  else c(name = join(first[seq_len(max_names)], tail = taxon), basis = sprintf("composed from the members' common names (%d of %d names)", max_names, length(first)))
}
