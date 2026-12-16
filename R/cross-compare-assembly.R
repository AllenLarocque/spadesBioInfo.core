# Compare community-assembly results across amplicons.

#' Compare assembly results (NST, SNM, FAVA, iCAMP) across amplicons.
#' @param rows named list of stacked source tables (from `readRunTables()`).
#' @param ds study design (unused here).
#' @param params list with `amplicons` and `subsets`.
#' @return `list(tables = list(assemblyAcross = <data.frame>), coverage)`; the table leads with `stream`.
#'   Each engine is compared only on the streams its amplicons share.
#' @export
compareAssembly <- function(rows, ds, params)
  .compareByStream("assembly", rows, params, c("nst", "snm", "fava", "icamp"), .assemblyOne)

# The assembly table of one stream.
.assemblyOne <- function(rows, selected, stream) {
  chr <- function(x) as.character(x)
  num <- function(x) as.numeric(x)
  piece <- function(engine, x, metric, comparison, group, group2, value, lower, upper, p, subset) {
    k <- nrow(x)
    na <- rep(NA_real_, k)
    data.frame(engine = rep(engine, k), metric = chr(metric), comparison = chr(comparison),
               group = chr(group), group2 = chr(group2), subset = chr(subset),
               selected = rep(NA, k), amplicon = chr(x$amplicon), value = num(value),
               lower = if (is.null(lower)) na else num(lower),
               upper = if (is.null(upper)) na else num(upper),
               p = if (is.null(p)) na else num(p), n = rep(NA_integer_, k),
               stringsAsFactors = FALSE)
  }
  has <- function(nm) !is.null(rows[[nm]]) && nrow(rows[[nm]]) > 0L
  parts <- list()
  if (has("nst")) { x <- rows$nst
    parts$nst <- piece("nst", x, paste(x$metric_space, x$index), x$comparison, x$group, x$group2,
                       x$value, NULL, NULL, x$boot_p, x$subset) }
  if (has("snm")) { x <- rows$snm
    parts$snm <- piece("snm", x, paste(x$source, x$metric), x$comparison, x$group, x$group2,
                       x$value, NULL, NULL, x$boot_p, x$subset) }
  if (has("fava")) { x <- rows$fava
    parts$fava <- piece("fava", x, rep("fava", nrow(x)), x$comparison, x$group, x$group2,
                        x$fava, NULL, NULL, x$boot_p, x$subset) }
  if (has("icamp")) { x <- rows$icamp
    parts$icamp <- piece("icamp", x, x$process, rep(NA_character_, nrow(x)), x$group, x$group2,
                         x$importance, x$ci_lower, x$ci_upper, NULL, x$subset) }
  out <- if (length(parts)) do.call(rbind, parts) else piece("x", data.frame(amplicon = character()),
    character(), character(), character(), character(), numeric(), NULL, NULL, NULL, character())
  rownames(out) <- NULL
  out$signal_fallback <- rep(NA, nrow(out))
  out$signal_ra_sig_adj <- out$signal_r_cumulative_ds <- out$signal_p_cumulative_ds <- rep(NA_real_, nrow(out))
  if (nrow(out) && has("icampSignal")) {
    sg <- rows$icampSignal
    i <- which(out$engine == "icamp")
    m <- match(paste(out$amplicon[i], out$subset[i], sep = "\r"), paste(sg$amplicon, sg$subset, sep = "\r"))
    out$n[i] <- as.integer(sg$n_samples[m])
    out$signal_fallback[i] <- as.logical(sg$fallback[m])
    out$signal_ra_sig_adj[i] <- num(sg$ra_sig_adj[m])
    out$signal_r_cumulative_ds[i] <- num(sg$r_cumulative_ds[m])
    out$signal_p_cumulative_ds[i] <- num(sg$p_cumulative_ds[m])
  }
  out$signal_fallback <- as.logical(out$signal_fallback)
  out$n <- as.integer(out$n)
  out$selected <- out$subset %in% selected
  out <- out[c("engine", "metric", "comparison", "group", "group2", "subset", "selected", "amplicon",
               "value", "lower", "upper", "p", "n", "signal_fallback", "signal_ra_sig_adj",
               "signal_r_cumulative_ds", "signal_p_cumulative_ds")]
  list(assemblyAcross = out)
}
