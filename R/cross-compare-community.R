# Compare ordination, constrained ordination and differential-abundance results across amplicons.

.emptyCommunity <- function() {
  data.frame(subset = character(), selected = logical(), analysis = character(),
             method = character(), distance = character(), term_or_rank = character(),
             statistic = character(), value = numeric(), n = integer(), amplicon = character(),
             stringsAsFactors = FALSE)
}

#' Compare community-level results across amplicons.
#' @param rows named list with `ordination`, `rda` and/or `da` (from `readRunTables()`).
#' @param ds study design (unused here).
#' @param params list with `amplicons`, `subsets` and `daQThreshold` (amplicon -> q cutoff).
#' @return `list(tables = list(communityAcross = <data.frame>), coverage)`; the table leads with
#'   `stream`. Each analysis is compared only on the streams its amplicons share.
#' @export
compareCommunity <- function(rows, ds, params) {
  amps <- intersect(params$amplicons, unique(as.character(rows$da$amplicon)))
  thr <- vapply(amps, function(a) .perAmplicon(params$daQThreshold, a), numeric(1))
  out <- .compareByStream("community", rows, params, c("ordination", "rda", "da"),
                          function(rows, selected, stream) .communityOne(rows, selected, thr))
  noCut <- amps[is.na(thr)]
  if (length(noCut))
    out$coverage <- rbind(out$coverage, data.frame(family = "community", amplicon = noCut,
      module = "differentialAbundance", table = "daResults", status = "present",
      detail = "no qCutoff recorded", stringsAsFactors = FALSE))
  out
}

# The community table of one stream. `thr`: amplicon -> q cutoff; NA counts no hits.
.communityOne <- function(rows, selected, thr) {
  chr <- as.character
  parts <- list()
  mk <- function(subset, analysis, method, distance, term, stat, value, n, amplicon) {
    k <- length(value)
    data.frame(subset = chr(subset), selected = rep(NA, k), analysis = rep(analysis, k),
               method = chr(method), distance = chr(distance), term_or_rank = chr(term),
               statistic = chr(stat), value = as.numeric(value), n = as.integer(n),
               amplicon = chr(amplicon), stringsAsFactors = FALSE)
  }
  na <- NA_character_
  o <- rows$ordination
  if (!is.null(o) && nrow(o)) {
    key <- paste(o$amplicon, o$subset, o$distance, sep = "\r")
    for (k in unique(key)) {
      x <- o[key == k, , drop = FALSE]
      label <- paste(sort(unique(chr(x$method))), collapse = ",")
      f <- x[which(chr(x$method) == sort(chr(x$method))[1L])[1L], ]
      st <- function(an, stats, cols) mk(f$subset, an, label, f$distance, na,
                                         stats, unlist(f[cols], use.names = FALSE),
                                         NA_integer_, f$amplicon)
      parts[[length(parts) + 1L]] <- st("permanova", c("F", "R2", "p"),
        c("permanova_F", "permanova_R2", "permanova_p"))
      parts[[length(parts) + 1L]] <- st("betadisper", c("F", "p"),
        c("betadisper_F", "betadisper_p"))
    }
  }
  r <- rows$rda
  if (!is.null(r) && nrow(r)) {
    for (i in seq_len(nrow(r))) {
      parts[[length(parts) + 1L]] <- mk(r$subset[i], "rda", r$method[i],
        r$transform_or_distance[i], na, c("r2", "adj_r2", "p"),
        c(r$r2[i], r$adj_r2[i], r$overall_p_restricted[i]), NA_integer_, r$amplicon[i])
    }
  }
  d <- rows$da
  if (!is.null(d) && nrow(d)) {
    strat <- c("subset", "engine", "model", "rank", "structure", "coef_type", "coef_name")
    for (a in intersect(names(thr)[!is.na(thr)], unique(chr(d$amplicon)))) {
      x <- d[d$amplicon == a, , drop = FALSE]
      key <- do.call(paste, c(lapply(strat, function(s) chr(x[[s]])), sep = "\r"))
      for (k in unique(key)) {
        y <- x[key == k, , drop = FALSE]
        ok <- (is.na(y$error) | !nzchar(chr(y$error))) & is.finite(y$qval)
        u <- y[ok, , drop = FALSE]
        tested <- length(unique(chr(u$taxon)))
        hits <- length(unique(chr(u$taxon[u$qval <= thr[[a]]])))
        N <- suppressWarnings(max(as.numeric(y$N), na.rm = TRUE))
        N <- if (is.finite(N)) as.integer(N) else NA_integer_
        meth <- paste(y$engine[1L], y$model[1L], y$structure[1L], y$coef_type[1L],
                      y$coef_name[1L], sep = "/")
        parts[[length(parts) + 1L]] <- mk(y$subset[1L], "da_hits", meth, na, y$rank[1L],
          c("hits", "tested"), c(hits, tested), N, a)
      }
    }
  }
  out <- if (length(parts)) do.call(rbind, parts) else .emptyCommunity()
  rownames(out) <- NULL
  out$selected <- out$subset %in% selected
  list(communityAcross = out[names(.emptyCommunity())])
}
