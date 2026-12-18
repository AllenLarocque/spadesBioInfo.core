# Assessment helpers: the flag schema shared by the normalisation checks, and guarded model
# helpers that never test the group role (layers 1 and 2 are treatment-blind).

.flagColumns <- c("layer", "check", "stream", "subset", "severity", "value", "threshold", "message")

.emptyFlags <- function() {
  data.frame(layer = integer(), check = character(), stream = character(),
             subset = character(), severity = character(), value = double(),
             threshold = double(), message = character(), stringsAsFactors = FALSE)
}

#' One or more assessment flag rows.
#'
#' @param layer integer layer, 1, 2 or 3.
#' @param check check id.
#' @param severity `"info"`, `"warn"` or `"refuse"`.
#' @param message plain-language message.
#' @param value,threshold the measured value and the limit it was compared with (`NA` if none).
#' @param stream,subset stream label and subset the row belongs to (`NA` if none).
#' @return a data.frame with columns `layer, check, stream, subset, severity, value, threshold,
#'   message`; arguments are recycled; a zero-length input gives a typed zero-row frame.
#' @export
assessmentFlag <- function(layer, check, severity, message, value = NA_real_,
                           threshold = NA_real_, stream = NA_character_, subset = NA_character_) {
  if (!all(severity %in% c("info", "warn", "refuse")))
    stop("severity must be one of info, warn or refuse.", call. = FALSE)
  if (!all(layer %in% 1:3))
    stop("layer must be 1, 2 or 3.", call. = FALSE)
  args <- list(layer, check, stream, subset, severity, value, threshold, message)
  n <- lengths(args)
  if (any(n == 0L)) return(.emptyFlags())
  data.frame(layer = as.integer(layer), check = as.character(check),
             stream = as.character(stream), subset = as.character(subset),
             severity = as.character(severity), value = as.double(value),
             threshold = as.double(threshold), message = as.character(message),
             stringsAsFactors = FALSE)
}

#' Row-bind flag frames.
#'
#' @param ... flag data.frames and lists of them; `NULL` is ignored.
#' @return one flag frame (a typed zero-row frame when nothing is given). Stops naming a
#'   missing column.
#' @export
bindFlags <- function(...) {
  items <- list(...)
  flat <- list()
  add <- function(x) {
    if (is.null(x)) return(invisible())
    if (is.data.frame(x)) flat[[length(flat) + 1L]] <<- x
    else if (is.list(x)) for (e in x) add(e)
    else stop("bindFlags() takes flag data.frames and lists of them.", call. = FALSE)
  }
  add(items)
  if (!length(flat)) return(.emptyFlags())
  for (f in flat) {
    miss <- setdiff(.flagColumns, names(f))
    if (length(miss))
      stop("flag frame lacks column(s): ", paste(miss, collapse = ", "), call. = FALSE)
  }
  out <- do.call(rbind, lapply(flat, function(f) f[, .flagColumns, drop = FALSE]))
  rownames(out) <- NULL
  out
}

.guardGroup <- function(group, tested) {
  if (!is.null(group) && length(group) && !all(is.na(group)) && any(group %in% tested))
    stop("'", paste(intersect(group, tested), collapse = "', '"),
         "' is the group role: layers 1 and 2 never test it.", call. = FALSE)
}

.assessNote <- function(note, extra = NULL, r2Name = "r2_partial") {
  out <- list(n = NA_integer_, df = NA_real_, estimate = NA_real_, conf_low = NA_real_,
              conf_high = NA_real_, r2 = NA_real_, F = NA_real_, p_value = NA_real_,
              note = note)
  names(out)[names(out) == "r2"] <- r2Name
  for (nm in names(extra)) out[[nm]] <- extra[[nm]]
  as.data.frame(out, stringsAsFactors = FALSE)
}

.checkColumns <- function(data, cols) {
  miss <- setdiff(cols, names(data))
  if (length(miss))
    stop("column(s) not in data: ", paste(miss, collapse = ", "),
         ". Terms must be plain column names (no interactions or transformations); ",
         "add a derived column to the data instead.", call. = FALSE)
}

.prepTerms <- function(data, tested, nuisance) {
  cols <- unique(c(tested, nuisance))
  for (cl in cols) if (is.character(data[[cl]]) || is.factor(data[[cl]]))
    data[[cl]] <- droplevels(as.factor(data[[cl]]))
  nuisance <- nuisance[vapply(nuisance, function(cl) {
    x <- data[[cl]]
    !(is.factor(x) && nlevels(x) < 2L)
  }, logical(1))]
  list(data = data, nuisance = nuisance)
}

#' Guarded linear model: one tested term after nuisance terms.
#'
#' Fits `response ~ nuisance + tested` and `response ~ nuisance` and compares them with `anova()`.
#' Stops when `group` is among `tested`.
#'
#' @param data data.frame. Rows with `NA` in a used column are dropped; `n` is the count used.
#'   `group` must be the group-role column itself; a copy of it under another name is not caught.
#' @param response,tested,nuisance column names (`nuisance` may be empty).
#' @param group the group-role column, or `NA`.
#' @return a one-row data.frame: `n, df, estimate, conf_low, conf_high` (single numeric `tested`
#'   only), `r2_partial` = (SSE_reduced - SSE_full) / SSE_reduced (the PARTIAL R2: the share of what
#'   the nuisance terms leave unexplained), `F, p_value, note`. Not comparable with
#'   `assessPermanova()`'s `r2`, which is a share of the total.
#' @export
assessLm <- function(data, response, tested, nuisance = character(), group = NA_character_) {
  .guardGroup(group, tested)
  aliased <- "aliased with the nuisance terms"
  cols <- unique(c(response, tested, nuisance))
  .checkColumns(data, cols)
  data <- data[stats::complete.cases(data[, cols, drop = FALSE]), , drop = FALSE]
  pt <- .prepTerms(data, tested, nuisance)
  data <- pt$data; nuisance <- pt$nuisance
  rhsRed <- if (length(nuisance)) paste(sprintf("`%s`", nuisance), collapse = " + ") else "1"
  rhsFull <- paste(c(if (length(nuisance)) rhsRed, sprintf("`%s`", tested)), collapse = " + ")
  fRed <- stats::as.formula(sprintf("`%s` ~ %s", response, rhsRed))
  fFull <- stats::as.formula(sprintf("`%s` ~ %s", response, rhsFull))
  if (nrow(data) < 2L) return(.assessNote("too few rows", list(n = nrow(data))))
  mRed <- stats::lm(fRed, data = data)
  mFull <- stats::lm(fFull, data = data)
  dfTested <- mRed$df.residual - mFull$df.residual
  if (dfTested < 1L)
    return(.assessNote(aliased, list(n = nrow(data))))
  if (mFull$df.residual < 1L)
    return(.assessNote("no residual degrees of freedom", list(n = nrow(data), df = dfTested)))
  an <- stats::anova(mRed, mFull)
  sseR <- sum(stats::residuals(mRed)^2); sseF <- sum(stats::residuals(mFull)^2)
  est <- lo <- hi <- NA_real_
  if (length(tested) == 1L && is.numeric(data[[tested]])) {
    cf <- stats::coef(mFull)[sprintf("`%s`", tested)]
    if (is.na(cf)) cf <- stats::coef(mFull)[tested]
    est <- unname(cf)
    ci <- stats::confint(mFull)[names(cf), ]
    lo <- unname(ci[1]); hi <- unname(ci[2])
  }
  data.frame(n = nrow(data), df = dfTested, estimate = est, conf_low = lo, conf_high = hi,
             r2_partial = if (sseR > 0) (sseR - sseF) / sseR else NA_real_,
             F = an$F[2], p_value = an$`Pr(>F)`[2], note = NA_character_,
             stringsAsFactors = FALSE)
}

#' Guarded PERMANOVA: one tested term after nuisance terms.
#'
#' `vegan::adonis2(d ~ nuisance + tested, by = "terms")`; permutations are restricted within
#' `strata` when given. The seed is applied without moving the caller's RNG. Stops when `group`
#' is among `tested`.
#'
#' @param d a `dist`.
#' @param data data.frame with one row per sample, matched to `d` by POSITION only (labels are not
#'   compared). Rows with `NA` in a used column (or in `strata`) are dropped together with the
#'   matching rows and columns of `d`; `n` is the count used.
#' @param tested,nuisance column names.
#' @param group the group-role column, or `NA`.
#' @param strata optional column (or vector) within which to permute.
#' @param permutations,seed permutation count and seed.
#' @return a one-row data.frame: `n, df, estimate, conf_low, conf_high` (NA), `r2` (the tested
#'   term's share of the TOTAL sum of squares, not a partial R2), `F` (pseudo-F), `p_value`, `note`.
#'   Same columns as `assessLm()` except `r2` for `r2_partial`; the two are different quantities.
#' @export
assessPermanova <- function(d, data, tested, nuisance = character(), group = NA_character_,
                            strata = NULL, permutations = 999, seed = 42) {
  .guardGroup(group, tested)
  aliased <- "aliased with the nuisance terms"
  dm <- as.matrix(d)
  if (nrow(data) != nrow(dm)) stop("`data` must have one row per sample in `d`.", call. = FALSE)
  .checkColumns(data, c(tested, nuisance))
  if (is.character(strata) && length(strata) == 1L) {
    if (!strata %in% names(data))
      stop("`strata` '", strata, "' is not a column of `data`.", call. = FALSE)
    if (strata %in% tested)
      stop("`strata` '", strata, "' is the tested term: permuting within it is meaningless.",
           call. = FALSE)
    strata <- data[[strata]]
  }
  keep <- stats::complete.cases(data[, unique(c(tested, nuisance)), drop = FALSE])
  if (!is.null(strata)) keep <- keep & !is.na(strata)
  data <- data[keep, , drop = FALSE]
  d <- stats::as.dist(dm[keep, keep, drop = FALSE])
  if (!is.null(strata)) strata <- strata[keep]
  pt <- .prepTerms(data, tested, nuisance)
  data <- pt$data; nuisance <- pt$nuisance
  rhs <- paste(sprintf("`%s`", c(nuisance, tested)), collapse = " + ")
  f <- stats::as.formula(paste("d ~", rhs))
  perm <- if (is.null(strata)) permutations
          else permute::how(nperm = permutations, blocks = factor(strata))
  oldSeed <- if (exists(".Random.seed", envir = globalenv())) get(".Random.seed", envir = globalenv())
  on.exit(if (is.null(oldSeed)) rm(list = ".Random.seed", envir = globalenv(), inherits = FALSE)
          else assign(".Random.seed", oldSeed, envir = globalenv()), add = TRUE)
  set.seed(seed)
  fit <- vegan::adonis2(f, data = data, permutations = perm, by = "terms")
  rows <- rownames(fit)
  tr <- paste0("`", tested, "`")
  hit <- which(rows %in% c(tested, tr))
  if (!length(hit)) return(.assessNote(aliased, list(n = nrow(data)), r2Name = "r2"))
  hit <- hit[length(hit)]
  data.frame(n = nrow(data), df = fit$Df[hit], estimate = NA_real_, conf_low = NA_real_,
             conf_high = NA_real_, r2 = fit$R2[hit], F = fit$F[hit],
             p_value = fit$`Pr(>F)`[hit], note = NA_character_, stringsAsFactors = FALSE)
}
