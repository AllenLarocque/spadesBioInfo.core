# Run manifest: one row per finished run, written next to the outputs and read by cross-run code.

.runInfoCols <- c("run_id", "run_start", "run_end", "amplicon", "stage", "git_commit",
                  "core_version", "viz_version", "modules")
.isoUtc <- function(x) format(x, "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")

#' Write the run manifest (one row) into `outputDir`.
#' @param outputDir folder to write into.
#' @param fileName file name, chosen by the caller.
#' @param runId,amplicon,stage identifiers of the run.
#' @param runStart,runEnd POSIXct times.
#' @param modules character vector of the modules that ran.
#' @return the file path, invisibly.
#' @export
writeRunInfo <- function(outputDir, fileName, runId, runStart, runEnd, amplicon, stage, modules) {
  gitCommit <- tryCatch({
    out <- suppressWarnings(system2("git", c("rev-parse", "HEAD"), stdout = TRUE, stderr = FALSE))
    st <- attr(out, "status")
    if (length(out) < 1L || (!is.null(st) && st != 0L)) NA_character_ else out[[1L]]
  }, error = function(e) NA_character_)
  ver <- function(p) tryCatch(as.character(utils::packageVersion(p)), error = function(e) NA_character_)
  df <- data.frame(run_id = runId, run_start = .isoUtc(runStart), run_end = .isoUtc(runEnd),
                   amplicon = amplicon, stage = stage, git_commit = gitCommit,
                   core_version = ver("spadesBioInfo.core"), viz_version = ver("spadesBioInfo.viz"),
                   modules = paste(modules, collapse = ";"), stringsAsFactors = FALSE)
  path <- file.path(outputDir, fileName)
  utils::write.csv(df, path, row.names = FALSE, na = "")
  invisible(path)
}

#' Read a run manifest.
#' @param folder run output folder.
#' @param fileName manifest file name.
#' @return a one-row data.frame; `modules` is a list column, times are POSIXct (UTC).
#' @export
readRunInfo <- function(folder, fileName = "runInfo.csv") {
  path <- file.path(folder, fileName)
  if (!file.exists(path)) stop("no ", fileName, " in ", folder, call. = FALSE)
  unreadable <- function(why) stop(fileName, " in ", folder, " is unreadable: ", why, call. = FALSE)
  df <- tryCatch(utils::read.csv(path, stringsAsFactors = FALSE, colClasses = "character", na.strings = ""),
                 error = function(e) unreadable(conditionMessage(e)))
  if (nrow(df) != 1L) unreadable("expected one row")
  if (!"run_start" %in% names(df)) unreadable("no run_start column")
  for (col in intersect(c("run_start", "run_end"), names(df)))
    df[[col]] <- as.POSIXct(df[[col]], tz = "UTC", format = "%Y-%m-%dT%H:%M:%SZ")
  if (is.na(df$run_start)) unreadable("run_start is missing or invalid")
  if ("modules" %in% names(df))
    df$modules <- lapply(df$modules, function(x) if (is.na(x)) character() else strsplit(x, ";", fixed = TRUE)[[1L]])
  df
}

#' Stop unless `folder` holds a finished full run of `amplicon`.
#' @param folder run output folder.
#' @param amplicon expected amplicon.
#' @return `TRUE`, invisibly.
#' @export
checkRunFinished <- function(folder, amplicon) {
  refuse <- function(why) stop("run folder ", folder, " is not usable: ", why, call. = FALSE)
  info <- tryCatch(readRunInfo(folder), error = function(e) refuse(conditionMessage(e)))
  miss <- setdiff(.runInfoCols, names(info))
  if (length(miss)) refuse(paste0("runInfo.csv lacks column(s) ", paste(miss, collapse = ", ")))
  if (!identical(info$stage, "full")) refuse(paste0("stage is '", info$stage, "', not 'full'"))
  if (!identical(info$amplicon, amplicon))
    refuse(paste0("amplicon is '", info$amplicon, "', expected '", amplicon, "'"))
  pf <- file.path(folder, "parameters.csv")
  if (!file.exists(pf)) refuse("no parameters.csv")
  if (is.na(info$run_end)) refuse("run_end is missing")
  if (as.numeric(info$run_end) < as.numeric(file.mtime(pf)) - 1)
    refuse("parameters.csv is newer than run_end (a later run did not finish)")
  invisible(TRUE)
}
