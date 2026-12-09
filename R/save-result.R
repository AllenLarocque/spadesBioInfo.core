#' Write a module's results into the standard output layout.
#'
#' Layout under <outputDir>/<moduleName>/:
#'   tables/<name>.csv and tables/<name>.rds   (one per named data.frame)
#'   models/<name>.rds                          (one per named model object)
#'   plots/<name>.rds and plots/<name>.png      (one per named ggplot/patchwork)
#'
#' @param outputDir  the project output path (e.g. outputPath(sim)).
#' @param moduleName subdirectory for this module's artifacts.
#' @param tables named list of data.frames.
#' @param models named list of fitted model objects.
#' @param plots  named list of ggplot/patchwork objects (NULL entries skipped). A plot that
#'   cannot be drawn keeps its .rds and gives a warning naming the .png. A plot with a numeric
#'   `attr(p, "saveSize") = c(width, height)` (inches) is written at that size, otherwise 8 x 8 (an invalid
#'   `saveSize` warns and gives 8 x 8).
#' @return invisibly the module output directory.
#' @export
saveResult <- function(outputDir, moduleName, tables = list(),
                       models = list(), plots = list()) {
  base <- file.path(outputDir, moduleName)
  for (d in c("tables", "models", "plots"))
    dir.create(file.path(base, d), recursive = TRUE, showWarnings = FALSE)

  for (nm in names(tables)) {
    utils::write.csv(tables[[nm]], file.path(base, "tables", paste0(nm, ".csv")),
                     row.names = FALSE)
    saveRDS(tables[[nm]], file.path(base, "tables", paste0(nm, ".rds")))
  }
  for (nm in names(models))
    saveRDS(models[[nm]], file.path(base, "models", paste0(nm, ".rds")))
  for (nm in names(plots)) {
    p <- plots[[nm]]
    if (is.null(p)) next
    saveRDS(p, file.path(base, "plots", paste0(nm, ".rds")))
    png <- file.path(base, "plots", paste0(nm, ".png"))
    size <- attr(p, "saveSize", exact = TRUE)
    if (!(is.numeric(size) && length(size) == 2L && all(is.finite(size)) && all(size > 0))) {
      if (!is.null(size))
        warning("saveResult: ignoring invalid saveSize for ", nm, call. = FALSE)
      size <- c(8, 8)
    }
    tryCatch(
      ggplot2::ggsave(png, plot = p, width = size[1], height = size[2], dpi = 100),
      error = function(e) warning("saveResult: could not write ", png, ": ",
                                  conditionMessage(e), call. = FALSE))
  }
  invisible(base)
}
