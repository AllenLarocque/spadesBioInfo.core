# Read one family of keyed tables from several finished runs, with a coverage record per table.

#' Describe one table to read from each run.
#' Every table is also keyed by `stream`, the normalisation stream its rows were computed on.
#' @param module module whose `tables/` folder holds it.
#' @param table table name (file `<table>.rds`).
#' @param keys,values names of the key and value columns it must have.
#' @param unique if `TRUE`, the key columns must not repeat.
#' @param extra optional extra columns to keep when present: a character vector, or a
#'   function of the table's column names returning the names to keep.
#' @return a list.
#' @export
crossSource <- function(module, table, keys, values, unique = TRUE, extra = NULL) {
  list(module = module, table = table, keys = union("stream", keys), values = values, unique = unique,
       extra = extra)
}

# The stream and cohort of each row. A run made before streams has neither column: its stream is NA and
# its cohort "all", as is the cohort of a row that has none.
.streamOf <- function(x) if (is.null(x[["stream"]])) rep(NA_character_, nrow(x)) else as.character(x[["stream"]])
.cohortOf <- function(x) {
  co <- if (is.null(x[["cohort"]])) rep(NA_character_, nrow(x)) else as.character(x[["cohort"]])
  ifelse(is.na(co), "all", co)
}

# Stack data.frames whose columns differ, filling missing columns with NA.
.rbindFill <- function(a, b) {
  if (is.null(a)) return(b)
  for (m in setdiff(names(b), names(a))) a[[m]] <- rep(NA, nrow(a))
  for (m in setdiff(names(a), names(b))) b[[m]] <- rep(NA, nrow(b))
  rbind(a, b[names(a)])
}

#' A coverage table with no rows.
#' @return a zero-row data.frame: family, amplicon, module, table, status, detail.
#' @export
emptyCoverage <- function() {
  data.frame(family = character(), amplicon = character(), module = character(),
             table = character(), status = character(), detail = character(),
             stringsAsFactors = FALSE)
}

#' Read the sources of one family from several runs.
#'
#' A table without a `stream` column (a run made before normalisation streams) is read as
#' `stream = NA`. Where `cohort` is a key, a table or row without one is read as `"all"`.
#' @param runs named character vector: amplicon -> run folder.
#' @param sources named list of `crossSource()` objects (names are the source names).
#' @param family label recorded in the coverage table.
#' @param runInfo named list: amplicon -> `readRunInfo()` result.
#' @return `list(rows, coverage)`: `rows` is a list by source of data.frames with a
#'   leading `amplicon` column (present tables only); `coverage` has one row per
#'   amplicon and source.
#' @export
readRunTables <- function(runs, sources, family, runInfo) {
  cov <- list()
  rows <- stats::setNames(vector("list", length(sources)), names(sources))
  for (amp in names(runs)) {
    info <- runInfo[[amp]]
    for (nm in names(sources)) {
      s <- sources[[nm]]
      file <- file.path(runs[[amp]], s$module, "tables", paste0(s$table, ".rds"))
      status <- "present"; detail <- NA_character_
      x <- NULL
      if (!file.exists(file)) {
        status <- "absent"
      } else if (!(s$module %in% info$modules[[1L]]) ||
                 as.numeric(file.mtime(file)) < as.numeric(info$run_start)) {
        status <- "stale"
      } else {
        x <- tryCatch(readRDS(file), error = function(e) e)
        if (inherits(x, "error") || !is.data.frame(x)) {
          status <- "unreadable"
          detail <- if (inherits(x, "error")) conditionMessage(x) else "not a data.frame"
          x <- NULL
        } else {
          own <- names(x)
          x[["stream"]] <- .streamOf(x)
          if ("cohort" %in% s$keys) x[["cohort"]] <- .cohortOf(x)
          missingCols <- setdiff(c(s$keys, s$values), names(x))
          if (length(missingCols)) {
            status <- "schema_mismatch"
            detail <- paste("missing column(s):", paste(missingCols, collapse = ", "))
            x <- NULL
          } else if (s$unique && anyDuplicated(x[s$keys]) > 0L) {
            status <- "schema_mismatch"
            d <- x[anyDuplicated(x[s$keys]), intersect(s$keys, own), drop = FALSE]
            detail <- paste("duplicate key:", paste(unlist(d), collapse = "/"))
            x <- NULL
          }
        }
      }
      if (!is.null(x)) {
        ex <- if (is.function(s$extra)) s$extra(names(x)) else intersect(s$extra, names(x))
        keep <- unique(c(s$keys, s$values, ex))
        x <- data.frame(amplicon = rep(amp, nrow(x)), x[keep],
                        stringsAsFactors = FALSE, check.names = FALSE)
        rows[[nm]] <- .rbindFill(rows[[nm]], x)
      }
      cov[[length(cov) + 1L]] <- data.frame(family = family, amplicon = amp, module = s$module,
                                            table = s$table, status = status, detail = detail,
                                            stringsAsFactors = FALSE)
    }
  }
  rows <- rows[!vapply(rows, is.null, logical(1))]
  list(rows = rows, coverage = if (length(cov)) do.call(rbind, cov) else emptyCoverage())
}
