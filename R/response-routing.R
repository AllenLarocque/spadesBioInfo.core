# Response routing shared by fitResponseModels and fitMLModels.
#
# Both modules must route responses the same way (a response that lives only in coreMetadata
# fails a module that reads only community metrics), so the policy lives here, in one place.
#
# Error messages say "responseRouting:" rather than naming either module, because naming
# one of them in the other's failure would misdirect whoever reads the log.

#' Attach per-core total read count to the core table.
#'
#' Sequencing depth is a MEASURED PROPERTY OF THE CORE, like bulk density — it
#' cannot be normalised away, and it is a legitimate covariate. It belongs with
#' the chemistry rather than being derived from a normalised object, so that it
#' can be modelled on the FULL core table instead of the rarefaction-surviving
#' subset (see `docs/FINDINGS.md` §9.6.1).
#'
#' `NA` for cores that were never sequenced (the metadata holds 298 cores;
#' `ps_raw` holds fewer), and `NA` for every core when no amplicon table is
#' available at all. The column is always present and always `double`, so a
#' downstream consumer never has to branch on its existence.
#'
#' Call this from `fitResponseModels`, not `prepCoreMetadata`: `prepCoreMetadata` runs first
#' (other modules consume `coreMetadata`), before any `ps_raw` producer, so there the column
#' would be all NA. An all-NA column still passes `response %in% names(coreMetadata)`, so the
#' routing guard would not fire and `lmer` would get a zero-row frame. Both objects exist by the
#' time `fitResponseModels` runs.
#'
#' @param core data.frame of per-core metadata; one row per core.
#' @param ps a `phyloseq` object (or `NULL` when no amplicon table exists).
#' @param idCol name of the column of `core` holding the sample ID that matches
#'   `phyloseq::sample_names(ps)`.
#' @return `core` with a `sequencing_depth` column appended. Row count and row
#'   order are unchanged.
#' @export
attachSequencingDepth <- function(core, ps, idCol) {
  if (!idCol %in% names(core))
    stop("attachSequencingDepth: '", idCol, "' is not a column of the core table.",
         call. = FALSE)

  core$sequencing_depth <- NA_real_
  if (is.null(ps)) return(core)

  d <- phyloseq::sample_sums(ps)
  # A core with no library gets NA on purpose: it was not sequenced, which is not 0 reads.
  core$sequencing_depth <- as.numeric(d[match(core[[idCol]], names(d))])
  core
}
#' Route a response to its natural sample set.
#'
#' Responses with NO sequence dependence (soil chemistry, vegetation, sequencing
#' depth) must be fitted on the FULL core table. Restricting them to the
#' rarefaction-surviving set is an unnecessary selection that is non-random by
#' treatment -- Control never loses a core, every other treatment does, because
#' library depth clusters by plot (soil carbon was attenuated 13-20%; docs/FINDINGS.md
#' 9.6.1).
#'
#' Anything not named in `coreResponses` is community-derived and keeps the
#' filtered metrics table it has always used.
#'
#' A core response that is not usable in `coreMetadata` is an error, never a silent fallback to
#' the filtered set. "Usable" is stronger than `%in% names()`: an all-NA column satisfies
#' presence and would give the fitter a zero-row frame, so absence and emptiness raise the same
#' way.
#'
#' @param response      character(1) response name.
#' @param coreResponses character vector of responses to fit on the core table.
#' @param coreMetadata  data.frame, the full core table.
#' @param metricsDf     data.frame of community-derived metrics (filtered set).
#'
#' @return list(data, source, n_obs, n_available): the rows to fit, which table
#'   they came from ("coreMetadata" or "ps_metrics" -- a retained legacy label for the
#'   community-metrics table, see the comment in the body), how many rows are fitted,
#'   and how many were available in that source before NA-dropping.
#' @export
resolveResponseSource <- function(response, coreResponses, coreMetadata, metricsDf) {
  stopifnot(is.character(response), length(response) == 1L)
  isCore <- length(coreResponses) > 0L && response %in% coreResponses
  src    <- if (isCore) coreMetadata else metricsDf
  # "ps_metrics" is a provenance label, not an object name: the metrics come from
  # ps_alphaBySubset joined with alphaBySample/phyloBySample. It is written into the
  # `sample_source` column of fitResponseModels' coefficients/glance outputs, so renaming it
  # would be a deliberate, documented output change.
  srcNm  <- if (isCore) "coreMetadata" else "ps_metrics"

  if (!.usableResponse(response, src)) {
    if (isCore)
      stop("responseRouting: '", response, "' is listed in the `coreResponses` ",
           "parameter but has no usable data in coreMetadata (it is absent, or ",
           "present and entirely NA). Add it there, or remove it from ",
           "`coreResponses` so it is fitted on the community-metric table.",
           call. = FALSE)
    stop("responseRouting: '", response, "' has no usable data in the ",
         "community-metric table (it is absent, or present and entirely NA). ",
         "If it is a core-level measurement, name it in the `coreResponses` ",
         "parameter so it is fitted on the full core table.", call. = FALSE)
  }

  d <- src[!is.na(src[[response]]), , drop = FALSE]
  list(data = d, source = srcNm, n_obs = nrow(d), n_available = nrow(src))
}
# Present and not entirely NA.
.usableResponse <- function(response, d) response %in% names(d) && !all(is.na(d[[response]]))

#' Resolve every (subset, response) pair BEFORE fitting anything.
#'
#' `resolveResponseSource()` is called lazily inside `sweepSubset()`'s fitting loop, so on its
#' own a misconfigured response is found only when the sweep reaches it, one per run, after the
#' whole upstream pipeline (hours). This runs the same guard over the whole design up front, so
#' the module fails in seconds with a complete list.
#'
#' @param datBySubset  named list of data.frames, one per subset, each the
#'   community-metrics frame of that subset (`ps_alphaBySubset[[subset]]`
#'   with its `alphaBySample` / `phyloBySample` rows joined by `joinSampleTables()`).
#' @param ds            the designSpec.
#' @param coreResponses character vector of responses fitted on `coreMetadata`.
#' @param coreMetadata  the full core table, or NULL.
#'
#' @return `TRUE`, invisibly-safe to ignore; raises with every problem listed if
#'   any response cannot be resolved.
#' @export
preflightResponses <- function(datBySubset, ds, coreResponses = character(0),
                               coreMetadata = NULL) {
  if (is.null(coreResponses)) coreResponses <- character(0)

  problems <- character(0)
  for (sname in names(datBySubset)) {
    responses <- responsesForSubset(ds, sname)
    for (resp in responses) {
      msg <- tryCatch({
        resolveResponseSource(resp, coreResponses, coreMetadata,
                              datBySubset[[sname]])
        NULL
      }, error = function(e) conditionMessage(e))
      if (!is.null(msg))
        problems <- c(problems, paste0("  [subset '", sname, "'] ", msg))
    }
  }

  .stopUnresolved(problems)
  TRUE
}

# Stop with every unresolved response listed; does nothing when there is none.
.stopUnresolved <- function(problems) {
  if (length(problems))
    stop("responseRouting: ", length(problems),
         " response(s) could not be resolved to a usable sample set. ",
         "NOTHING was fitted. Every problem is listed below — fix them all in ",
         "one pass rather than rediscovering them one run at a time:\n",
         paste(problems, collapse = "\n"), call. = FALSE)
}

#' One data.frame of samples and metrics per stream and subset.
#'
#' A frame holds the samples with a row for that stream and subset in any of `tables`: their
#' `sample_data` with every metric that exists for that stream and subset joined by sample id
#' ([joinSampleTables()]), and unused factor levels dropped. A sample missing from one table has
#' NA there. Every row must name a stream: a value that does not depend on normalisation belongs
#' in `coreMetadata`, where it is not cut to the samples a stream kept.
#'
#' @param ps `ps_filtered`: the `sample_data`, in this sample order.
#' @param tables named list of tables keyed by `sampleId`, `subset` and `stream`
#'   (`alphaBySample`, `phyloBySample`).
#' @param depths `NULL`, or `rawDepthBySample` (one row per sample: `sampleId`,
#'   `sampling_depth_raw`). When given, every frame gets the natural log of it as the column
#'   [depthCovariate()]; a sample of a frame without a depth is an error.
#' @return `[[stream]][[subset]]` data.frames, rownames = sample ids. Only combinations with rows.
#' @export
responseFrames <- function(ps, tables, depths = NULL) {
  fn <- "responseFrames"
  .checkTableList(tables, fn)
  for (nm in names(tables)) {
    validateBySample(tables[[nm]], nm, keys = c("sampleId", "subset", "stream"))
    if (anyNA(tables[[nm]]$stream))
      stop(fn, ": ", nm, " has rows with no stream (NA). Put a response that does not depend on ",
           "normalisation in coreMetadata and name it in `coreResponses`.", call. = FALSE)
  }
  rows <- do.call(rbind, lapply(unname(tables), function(t)
    data.frame(sampleId = t$sampleId, subset = t$subset, stream = t$stream, stringsAsFactors = FALSE)))
  if (!is.null(depths))
    tables <- c(tables, list(rawDepthBySample = .logDepths(depths, unique(rows$sampleId), fn)))

  sapply(unique(rows$stream), function(stream) {
    ofStream <- rows[rows$stream == stream, ]
    sapply(unique(ofStream$subset), function(subset) {
      joined <- joinSampleTables(ps, tables, subset = subset, stream = stream)
      d <- data.frame(phyloseq::sample_data(joined), check.names = FALSE)
      droplevels(d[rownames(d) %in% ofStream$sampleId[ofStream$subset == subset], , drop = FALSE])
    }, simplify = FALSE)
  }, simplify = FALSE)
}

# rawDepthBySample as a table holding only the depth covariate; `needed` samples must have one.
.logDepths <- function(depths, needed, fn) {
  validateBySample(depths, "rawDepthBySample")
  if (!"sampling_depth_raw" %in% names(depths))
    stop(fn, ": rawDepthBySample has no sampling_depth_raw column.", call. = FALSE)
  d <- depths$sampling_depth_raw
  without <- setdiff(needed, depths$sampleId[!is.na(d) & d > 0])
  if (length(without))
    stop(fn, ": ", length(without), " sample(s) have no raw depth in rawDepthBySample: ",
         paste(utils::head(without, 10L), collapse = ", "), ".", call. = FALSE)
  out <- data.frame(sampleId = depths$sampleId, stringsAsFactors = FALSE)
  out[[depthCovariate()]] <- log(d)
  out
}

#' The samples of one stream and subset that alpha models may use.
#'
#' A sample counts when it has a value for every Hill number in the table, so the responses of a
#' fixed cohort share their samples, and `hill_method` does not mark its row `"extrapolated"`.
#'
#' @param alphaBySample the table, keyed by `sampleId`, `subset` and `stream`, with `hill_method`
#'   (`observed`, `interpolated`, `extrapolated`, or NA where it does not apply).
#' @param stream,subset the stream label and the subset name. One that the table does not have is
#'   an error.
#' @return sample ids; `character(0)` when that subset has no rows in that stream.
#' @export
alphaSamples <- function(alphaBySample, stream, subset) {
  fn <- "alphaSamples"
  validateBySample(alphaBySample, "alphaBySample", keys = c("sampleId", "subset", "stream"))
  hill <- intersect(paste0("hill_q", 0:2), names(alphaBySample))
  if (!length(hill) || !"hill_method" %in% names(alphaBySample))
    stop(fn, ": alphaBySample needs the Hill number columns (hill_q0, ...) and hill_method.",
         call. = FALSE)
  if (!stream %in% alphaBySample$stream)
    stop(fn, ": alphaBySample has no stream '", stream, "'; it has: ",
         paste(unique(alphaBySample$stream), collapse = ", "), ".", call. = FALSE)
  if (!subset %in% alphaBySample$subset)
    stop(fn, ": alphaBySample has no subset '", subset, "'; it has: ",
         paste(unique(alphaBySample$subset), collapse = ", "), ".", call. = FALSE)
  hasValue <- Reduce(`&`, lapply(hill, function(h) !is.na(alphaBySample[[h]])))
  alphaBySample$sampleId[alphaBySample$stream %in% stream & alphaBySample$subset == subset &
                           hasValue & !alphaBySample$hill_method %in% "extrapolated"]
}

#' The responses of a subset that a frame has data for.
#'
#' @param ds the designSpec.
#' @param subset the subset name.
#' @param frame one data.frame of [responseFrames()].
#' @return response names with a column in `frame` that is not entirely NA. A core response whose
#'   column is on `sample_data` is included; callers fit those once from `coreMetadata`, so they
#'   remove `coreResponses`. Extrapolated Hill numbers count as data: set them to NA in the frame
#'   (see [alphaSamples()]) before this and [preflightFrames()].
#' @export
responsesForFrame <- function(ds, subset, frame) {
  responses <- responsesForSubset(ds, subset)
  responses[vapply(responses, .usableResponse, logical(1), d = frame)]
}

#' Check every response of every subset before fitting anything, over all streams.
#'
#' The [preflightResponses()] check for the frames of [responseFrames()]. Streams supply different
#' metrics, so a community response only has to be usable in one stream of the subset; a core
#' response must be usable in `coreMetadata`.
#'
#' @param frames `[[stream]][[subset]]` data.frames.
#' @param ds the designSpec.
#' @param coreResponses responses fitted on `coreMetadata`.
#' @param coreMetadata the full core table, or NULL.
#' @return `TRUE`; stops with every problem listed.
#' @export
preflightFrames <- function(frames, ds, coreResponses = character(0), coreMetadata = NULL) {
  subsets <- unique(unlist(lapply(frames, names), use.names = FALSE))
  if (!length(subsets))
    stop("responseRouting: no stream has a subset with samples, so there is nothing to fit.",
         call. = FALSE)
  problems <- character(0)
  for (subset in subsets) {
    ofSubset <- Filter(Negate(is.null), lapply(frames, `[[`, subset))
    for (resp in responsesForSubset(ds, subset)) {
      msg <- NULL
      if (resp %in% coreResponses)
        msg <- tryCatch({ resolveResponseSource(resp, coreResponses, coreMetadata, NULL); NULL },
                        error = conditionMessage)
      else if (!any(vapply(ofSubset, function(d) .usableResponse(resp, d), logical(1))))
        msg <- paste0("'", resp, "' has no usable data in any stream (",
                      paste(names(ofSubset), collapse = ", "), "): it is absent, or present and ",
                      "entirely NA. If it is a core-level measurement, name it in the ",
                      "`coreResponses` parameter so it is fitted on the full core table.")
      if (!is.null(msg)) problems <- c(problems, paste0("  [subset '", subset, "'] ", msg))
    }
  }
  .stopUnresolved(problems)
  TRUE
}
