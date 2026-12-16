# Compare per-sample alpha and phylogenetic diversity across amplicons.

.emptyAlphaAcross <- function() {
  data.frame(id = character(), group = character(), subset = character(), selected = logical(),
             metric = character(), amplicon = character(), value = numeric(),
             hill_size = numeric(), stringsAsFactors = FALSE)
}

.emptyAlphaCor <- function() {
  data.frame(subset = character(), metric = character(), amplicon_a = character(),
             amplicon_b = character(), scope = character(), group = character(), rho = numeric(),
             n = integer(), reason = character(), stringsAsFactors = FALSE)
}

# Numeric metric columns of one alpha or phylo source table.
.alphaMetrics <- function(df, phylo = FALSE) {
  m <- intersect(if (phylo) phyloMetricColumns() else alphaMetricColumns(), names(df))
  if (!phylo) {
    m <- m[!grepl("(_lo|_hi|_oracle)$", m)]
    m <- setdiff(m, c("hill_method", "coverage", "breakaway_se", "breakaway_model", "breakaway_converged",
                      "breakaway_reason"))
  }
  m[vapply(m, function(n) is.numeric(df[[n]]), logical(1))]
}

# Spearman rho on finite pairs, with n and the reason it is missing.
.spearmanRow <- function(x, y) {
  ok <- is.finite(x) & is.finite(y)
  x <- x[ok]; y <- y[ok]
  n <- length(x)
  if (n < 5L) return(list(rho = NA_real_, n = n, reason = "fewer than 5 pairs"))
  if (length(unique(x)) < 2L || length(unique(y)) < 2L) {
    return(list(rho = NA_real_, n = n, reason = "constant"))
  }
  list(rho = unname(stats::cor(x, y, method = "spearman")), n = n, reason = NA_character_)
}

#' Compare alpha and phylogenetic diversity across amplicons.
#'
#' A stream is compared only with the same stream, on the samples every amplicon has on it. Hill
#' numbers that had to be extrapolated (`hill_method`) are left out: they follow sequencing depth.
#' @param rows named list with `alpha` and/or `phylo` (from `readRunTables()`).
#' @param ds study design (unused here).
#' @param params list with `amplicons`, `subsets`, `alphaIds` (shared joinable ids), `design`
#'   (data.frame with `id` and `group`), optional `hillSize` (amplicon -> Hill size, the run's base
#'   depth; `hill_size` is `NA` on streams at another depth or none) and `subsetPairs`.
#' @return `list(tables = list(alphaAcross, alphaAcrossCorrelation), coverage)`; both tables lead
#'   with `stream`.
#' @export
compareAlpha <- function(rows, ds, params) {
  ids <- as.character(params$alphaIds)
  vp <- NULL
  if (length(params$subsetPairs)) {
    stackedAll <- .stackSubsets(rows, c("alpha", "phylo"))
    avail <- lapply(stats::setNames(params$amplicons, params$amplicons),
                    function(a) unique(stackedAll$subset[stackedAll$amplicon == a]))
    vp <- validateSubsetPairs(params$subsetPairs, params$amplicons, avail)
  }
  out <- .compareByStream("alpha", rows, params, c("alpha", "phylo"), function(rows, selected, stream)
    .alphaOne(rows, selected, .streamIds(rows, ids, params$amplicons), vp, params,
              # the run's one Hill size is its base depth
              if (is.na(stream) || grepl("@base$", stream)) params$hillSize))
  if (!length(ids))
    out$coverage <- rbind(out$coverage, data.frame(family = "alpha", amplicon = NA_character_,
                   module = NA_character_, table = NA_character_, status = "no_matched_cores",
                   detail = NA_character_, stringsAsFactors = FALSE))
  out
}

# The `ids` every amplicon has on one stream: in its alpha rows or, where those do not cover every
# amplicon, its phylo rows. All of `ids` when neither does.
.streamIds <- function(rows, ids, amplicons) {
  for (x in rows[intersect(c("alpha", "phylo"), names(rows))]) if (all(amplicons %in% x$amplicon)) {
    for (a in amplicons) ids <- intersect(ids, as.character(x$sampleId[x$amplicon == a]))
    break
  }
  ids
}

# The alpha tables of one stream. `vp`: validated subset pairs, or NULL.
.alphaOne <- function(rows, selected, ids, vp, params, hillSize) {
  empty <- list(alphaAcross = .emptyAlphaAcross(), alphaAcrossCorrelation = .emptyAlphaCor())
  design <- params$design
  long <- list()
  for (nm in c("alpha", "phylo")) {
    x <- rows[[nm]]
    if (is.null(x) || !nrow(x)) next
    x <- x[as.character(x$sampleId) %in% ids, , drop = FALSE]
    for (m in .alphaMetrics(x, phylo = nm == "phylo")) {
      v <- as.numeric(x[[m]])
      if (grepl("^hill_q", m)) v[x[["hill_method"]] %in% "extrapolated"] <- NA
      k <- !is.na(v)
      if (!any(k)) next
      long[[length(long) + 1L]] <- data.frame(
        id = as.character(x$sampleId[k]), subset = as.character(x$subset[k]), metric = m,
        amplicon = as.character(x$amplicon[k]), value = v[k], stringsAsFactors = FALSE)
    }
  }
  if (!length(long)) return(empty)
  L <- do.call(rbind, long)
  rownames(L) <- NULL
  grp <- as.character(design$group[match(L$id, design$id)])
  hs <- vapply(L$amplicon, function(a) {
    .perAmplicon(hillSize, a)
  }, numeric(1), USE.NAMES = FALSE)
  hs[!grepl("^hill_q", L$metric)] <- NA_real_
  across <- data.frame(id = L$id, group = grp, subset = L$subset,
                       selected = L$subset %in% selected, metric = L$metric,
                       amplicon = L$amplicon, value = L$value, hill_size = hs,
                       stringsAsFactors = FALSE)

  amps <- params$amplicons
  levs <- unique(as.character(design$group[as.character(design$id) %in% ids]))
  levs <- levs[!is.na(levs)]
  gOf <- function(i) as.character(design$group[match(i, design$id)])
  corSet <- function(label, subsetOf) {
    out <- list()
    if (length(amps) < 2L) return(out)
    for (i in seq_len(length(amps) - 1L)) for (j in (i + 1L):length(amps)) {
      a <- amps[i]; b <- amps[j]
      La <- L[L$amplicon == a & L$subset == subsetOf[[a]], , drop = FALSE]
      Lb <- L[L$amplicon == b & L$subset == subsetOf[[b]], , drop = FALSE]
      for (m in intersect(unique(La$metric), unique(Lb$metric))) {
        xa <- La[La$metric == m, , drop = FALSE]; xb <- Lb[Lb$metric == m, , drop = FALSE]
        common <- intersect(xa$id, xb$id)
        va <- xa$value[match(common, xa$id)]; vb <- xb$value[match(common, xb$id)]
        g <- gOf(common)
        add <- function(scope, group, sel) {
          r <- .spearmanRow(va[sel], vb[sel])
          out[[length(out) + 1L]] <<- data.frame(
            subset = label, metric = m, amplicon_a = a, amplicon_b = b, scope = scope,
            group = group, rho = r$rho, n = as.integer(r$n), reason = r$reason,
            stringsAsFactors = FALSE)
        }
        add("pooled", NA_character_, rep(TRUE, length(common)))
        for (lv in levs) add("within_group", lv, !is.na(g) & g == lv)
      }
    }
    out
  }
  parts <- list()
  for (s in selected) parts <- c(parts, corSet(s, stats::setNames(rep(list(s), length(amps)), amps)))
  if (!is.null(vp)) {
    for (lab in unique(vp$label)) {
      one <- vp[vp$label == lab, ]
      parts <- c(parts, corSet(lab, as.list(stats::setNames(one$subset, one$amplicon))))
    }
  }
  cor <- if (length(parts)) do.call(rbind, parts) else .emptyAlphaCor()
  rownames(cor) <- NULL
  list(alphaAcross = across, alphaAcrossCorrelation = cor)
}
