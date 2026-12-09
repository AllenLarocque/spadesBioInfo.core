# Cross-run design check and run provenance.

#' Check that runs agree on the study design for the samples they share.
#' @param runs named character vector: amplicon -> run folder.
#' @param ds a `designSpec` with roles.
#' @return data.frame(id, group): ids found in every run, group as character.
#' @export
checkRunDesign <- function(runs, ds) {
  idCol <- designRole(ds, "id")
  groupCol <- designRole(ds, "group")
  cols <- unique(stats::na.omit(c(groupCol, designRole(ds, "strata"), designRole(ds, "unit"),
                                  designRole(ds, "continuous"))))
  metas <- lapply(runs, function(f) {
    mf <- file.path(f, "prepCoreMetadata", "tables", "coreMetadata.rds")
    if (!file.exists(mf)) stop("no coreMetadata.rds in ", f, call. = FALSE)
    m <- readRDS(mf)
    for (cl in c(idCol, cols))
      if (!cl %in% names(m)) stop("column '", cl, "' is missing from coreMetadata in ", f, call. = FALSE)
    ids <- as.character(m[[idCol]])
    if (anyDuplicated(ids))
      stop("duplicate ids in ", f, ": ", paste(utils::head(unique(ids[duplicated(ids)]), 5L), collapse = ", "),
           call. = FALSE)
    m
  })
  shared <- Reduce(intersect, lapply(metas, function(m) as.character(m[[idCol]])))
  pick <- function(m, cl) as.character(m[[cl]])[match(shared, as.character(m[[idCol]]))]
  for (cl in cols) {
    ref <- pick(metas[[1L]], cl)
    for (m in metas[-1L]) {
      v <- pick(m, cl)
      bad <- !(is.na(ref) & is.na(v)) & (is.na(ref) | is.na(v) | ref != v)
      if (any(bad))
        stop("design column '", cl, "' differs between runs for ids: ",
             paste(utils::head(shared[bad], 5L), collapse = ", "), call. = FALSE)
    }
  }
  data.frame(id = shared, group = pick(metas[[1L]], groupCol), stringsAsFactors = FALSE)
}

#' One provenance row per run: manifest fields and sample counts.
#' @param runs named character vector: amplicon -> run folder.
#' @param runInfo named list: amplicon -> `readRunInfo()` result.
#' @param alphaIds named list: amplicon -> `list(all, design)` of ids, or `NULL`.
#' @return a data.frame, one row per run.
#' @export
runProvenance <- function(runs, runInfo, alphaIds) {
  amps <- names(runs)
  inter <- lapply(amps, function(a) {
    x <- alphaIds[[a]]
    if (is.null(x)) NULL else intersect(x$all, x$design)
  })
  nShared <- if (any(vapply(inter, is.null, logical(1)))) NA_integer_
             else length(Reduce(intersect, inter))
  rows <- lapply(seq_along(amps), function(i) {
    a <- amps[i]; info <- runInfo[[a]]; x <- alphaIds[[a]]
    data.frame(amplicon = a, folder = unname(runs[[a]]), run_id = info$run_id,
               run_start = info$run_start, run_end = info$run_end,
               git_commit = info$git_commit, core_version = info$core_version,
               viz_version = info$viz_version,
               n_samples = if (is.null(x)) NA_integer_ else length(x$all),
               n_not_in_metadata = if (is.null(x)) NA_integer_ else length(setdiff(x$all, x$design)),
               n_shared = nShared, stringsAsFactors = FALSE)
  })
  do.call(rbind, rows)
}
