# Compare response-model effects across amplicons.

#' Flag response-model strata whose results are numerically identical across amplicons.
#'
#' A `subset x response x structure` stratum is flagged when every amplicon has it, with equal
#' `formula`, `family`, `n_obs`, `sample_source`, the same terms, and equal `estimate` and
#' `std_error`. Two values are equal when `a == b` (including both `NA`) or
#' `abs(a - b) <= tol * max(abs(a), abs(b))`.
#' @param coef stacked `coefficients` rows (with `amplicon`).
#' @param glance stacked `glance` rows (with `amplicon`, `subset`, `model_id`, `n_obs`).
#' @param tol relative tolerance.
#' @param amplicons the amplicons a stratum must have; default those present in `coef`.
#' @return logical vector, one per row of `coef`.
#' @export
flagNumericallyIdentical <- function(coef, glance, tol = 1e-8, amplicons = unique(as.character(coef$amplicon))) {
  out <- rep(FALSE, nrow(coef))
  if (!nrow(coef)) return(out)
  eq <- function(a, b) {
    same <- (is.na(a) & is.na(b)) | (!is.na(a) & !is.na(b) & a == b)
    close <- !is.na(a) & !is.na(b) & abs(a - b) <= tol * pmax(abs(a), abs(b))
    same | close
  }
  nobs <- glance$n_obs[match(paste(coef$amplicon, coef$subset, coef$model_id, sep = "\r"),
                             paste(glance$amplicon, glance$subset, glance$model_id, sep = "\r"))]
  allAmp <- unique(as.character(amplicons))
  key <- paste(coef$subset, coef$response, coef$structure, sep = "\r")
  one <- function(v) paste(sort(unique(as.character(v))), collapse = "\r")
  for (k in unique(key)) {
    i <- which(key == k)
    amps <- unique(as.character(coef$amplicon[i]))
    if (length(allAmp) < 2L || !setequal(amps, allAmp)) next
    ref <- NULL; ok <- TRUE
    for (a in amps) {
      j <- i[coef$amplicon[i] == a]
      if (anyNA(nobs[j])) { ok <- FALSE; break }
      meta <- c(one(coef$formula[j]), one(coef$family[j]), one(coef$sample_source[j]), one(nobs[j]))
      o <- order(coef$term[j]); j <- j[o]
      cur <- list(meta = meta, term = as.character(coef$term[j]),
                  est = as.numeric(coef$estimate[j]), se = as.numeric(coef$std_error[j]))
      if (is.null(ref)) { ref <- cur; next }
      if (!identical(cur$meta, ref$meta) || !identical(cur$term, ref$term) ||
          !all(eq(cur$est, ref$est)) || !all(eq(cur$se, ref$se))) { ok <- FALSE; break }
    }
    if (ok) out[i] <- TRUE
  }
  out
}

#' Compare response-model effects across amplicons.
#' @param rows named list with `coefficients` and `glance` (from `readRunTables()`).
#' @param ds study design (unused here).
#' @param params list with `amplicons` and `subsets`.
#' @return `list(tables = list(responseEffectsAcross = <data.frame>), coverage)`.
#' @export
compareResponse <- function(rows, ds, params) {
  cf <- rows$coefficients
  gl <- rows$glance
  if (is.null(cf)) cf <- data.frame(amplicon = character(), subset = character(), response = character(),
                                    structure = character(), term = character(), estimate = numeric(),
                                    std_error = numeric(), conf_low = numeric(), conf_high = numeric(),
                                    p_value = numeric(), model_id = character(), formula = character(),
                                    family = character(), sample_source = character())
  if (is.null(gl)) gl <- data.frame(amplicon = character(), subset = character(), model_id = character(),
                                    n_obs = integer(), converged = logical())
  m <- match(paste(cf$amplicon, cf$subset, cf$model_id, sep = "\r"), paste(gl$amplicon, gl$subset, gl$model_id, sep = "\r"))
  ch <- .chooseSubsets("response", .stackSubsets(list(coefficients = cf), "coefficients"), params)
  out <- data.frame(subset = as.character(cf$subset), selected = as.character(cf$subset) %in% ch$selected,
                    response = as.character(cf$response), structure = as.character(cf$structure),
                    term = as.character(cf$term), amplicon = as.character(cf$amplicon),
                    estimate = as.numeric(cf$estimate), conf_low = as.numeric(cf$conf_low),
                    conf_high = as.numeric(cf$conf_high), p_value = as.numeric(cf$p_value),
                    converged = as.logical(gl$converged[m]), n_obs = as.integer(gl$n_obs[m]),
                    numerically_identical = flagNumericallyIdentical(cf, gl, amplicons = if (is.null(params$amplicons)) unique(as.character(cf$amplicon)) else params$amplicons),
                    stringsAsFactors = FALSE)
  list(tables = list(responseEffectsAcross = out), coverage = ch$coverage)
}
