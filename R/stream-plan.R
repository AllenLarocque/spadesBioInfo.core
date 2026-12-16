# The stream plan: which analysis gets which streams (spec 6.1, 6.3).

#' The default plan, module -> stream labels. `@*` stands for every available
#' depth, `-r*` for the check draws `-r1 .. -r<drawChecks>`.
#' @export
defaultStreamPlan <- function() list(
  calcAlphaDiversity      = c("analyticRarefaction@*", "rawDepth", "asymptotic", "coverageRarefaction"),
  calcPhyloDiversity      = "rawDepth",
  unconstrainedOrdination = c("repeatedRarefaction@base", "relative", "clr"),
  constrainedOrdination   = c("repeatedRarefaction@base", "relative"),
  spatialStructure        = c("repeatedRarefaction@base", "relative"),
  differentialAbundance   = "rawDepth",
  communityAssemblyNST    = c("singleRarefaction@base", "singleRarefaction@base-r*"),
  communityAssemblyICAMP  = c("singleRarefaction@base", "singleRarefaction@base-r*"),
  communityAssemblySNM    = "repeatedRarefaction@base",
  communityAssemblyFAVA   = "raw")

#' What each module needs of a stream: what it must serve and the properties required.
#' @export
streamNeeds <- function() {
  need <- function(serves, properties = character()) list(serves = serves, properties = properties)
  list(calcAlphaDiversity      = need("alpha"),
       calcPhyloDiversity      = need("table"),
       unconstrainedOrdination = need("distance"),
       constrainedOrdination   = need("distance"),
       spatialStructure        = need("distance"),
       differentialAbundance   = need("table"),
       communityAssemblyNST    = need("table"),
       communityAssemblyICAMP  = need("table"),
       communityAssemblySNM    = need("draws", c("integerCounts", "equalDepth")),
       communityAssemblyFAVA   = need("table"))
}

#' The log whole-community raw depth covariate that `rawDepth` streams add.
#' @export
depthCovariate <- function() "logRawDepth"

#' The lead stream of a module: the first label of its plan entry whose method is not exploratory,
#' or the first label when all are. Stops when the plan has no entry for the module.
#' @export
leadStream <- function(plan, module) {
  labels <- plan[[module]]
  if (!length(labels)) stop("leadStream: the stream plan has no entry for module ", module, ".", call. = FALSE)
  exploratory <- vapply(sub("@.*$", "", labels), function(m) isTRUE(streamMethods()[[m]]$exploratory), logical(1))
  labels[[if (all(exploratory)) 1L else which(!exploratory)[1L]]]
}

# Expand `@*` and `-r*` in one module's labels.
.expandLabels <- function(labels, depthLabels, drawChecks) {
  out <- character()
  for (l in labels) {
    one <- if (grepl("@*", l, fixed = TRUE)) paste0(sub("@\\*.*$", "@", l), depthLabels,
                                                   sub("^.*@\\*", "", l)) else l
    for (x in one) {
      if (!grepl("-r*", x, fixed = TRUE)) out <- c(out, x)
      else if (drawChecks >= 1L)
        out <- c(out, paste0(sub("-r\\*$", "", x), "-r", seq_len(drawChecks)))
    }
  }
  out
}

# Check one label; returns its method, or stops/messages. NULL = drop (collapsed depth).
.checkLabel <- function(module, label, depths, needs) {
  where <- paste0("streamPlan for ", module, ", stream '", label, "': ")
  method <- sub("@.*$", "", label)
  m <- streamMethods()[[method]]
  if (is.null(m))
    stop(where, "unknown method '", method, "'. Known: ",
         paste(names(streamMethods()), collapse = ", "), ".", call. = FALSE)
  hasDepth <- grepl("@", label, fixed = TRUE)
  if (m$depths == "none" && hasDepth)
    stop(where, "'", method, "' takes no depth label; use '", method, "'.", call. = FALSE)
  if (m$depths != "none" && !hasDepth)
    stop(where, "'", method, "' needs a depth label; use '", method, "@<depth>'.", call. = FALSE)
  if (grepl("-r[0-9]+$", label) && method != "singleRarefaction")
    stop(where, "only 'singleRarefaction' has check draws ('-r<i>').", call. = FALSE)
  if (hasDepth) {
    dl <- sub("-r[0-9]+$", "", sub("^[^@]*@", "", label))
    avail <- depths$label[depths$label %in% dl]
    if (!length(avail))
      stop(where, "depth label '", dl, "' is not available; use one of: ",
           paste(depths$label[!is.na(depths$depth)], collapse = ", "), ".", call. = FALSE)
    if (is.na(depths$depth[match(dl, depths$label)])) {
      message(where, "dropped; the depth '", dl, "' is collapsed (no usable depth).")
      return(NULL)
    }
    if (m$depths == "base" && dl != "base")
      stop(where, "'", method, "' runs at the base depth only; use '", method, "@base'.", call. = FALSE)
  }
  if (!is.null(needs)) {
    lacks <- setdiff(needs$serves, m$serves)
    lackP <- setdiff(needs$properties, m$properties)
    if (length(lacks) || length(lackP))
      stop(where, "module ", module, " needs a stream that serves ",
           paste(needs$serves, collapse = ", "),
           if (length(needs$properties)) paste0(" with ", paste(needs$properties, collapse = ", ")),
           "; '", method, "' ",
           if (length(lacks)) paste0("does not serve ", paste(lacks, collapse = ", ")),
           if (length(lacks) && length(lackP)) " and ",
           if (length(lackP)) paste0("lacks ", paste(lackP, collapse = ", ")),
           ". Serves: ", paste(m$serves, collapse = ", "), ".", call. = FALSE)
  }
  method
}

#' Resolve the stream plan for the modules in the run. `plan` is `"auto"` or a
#' named list of overrides (module -> labels); unlisted modules keep their
#' defaults. `depths` is a data.frame (`label`, `depth`; `NA` = collapsed).
#' Returns module -> labels for the modules in `modules` that have an entry.
#' @export
resolveStreamPlan <- function(plan = "auto", modules, depths, drawChecks = 0L) {
  entries <- defaultStreamPlan()
  if (!identical(plan, "auto")) entries[names(plan)] <- plan
  entries <- entries[names(entries) %in% modules]
  needs <- streamNeeds()
  depthLabels <- depths$label[!is.na(depths$depth)]
  out <- list()
  for (mod in names(entries)) {
    labels <- .expandLabels(entries[[mod]], depthLabels, drawChecks)
    if (anyDuplicated(labels))
      stop("streamPlan for ", mod, ": stream '", labels[anyDuplicated(labels)], "' is listed twice.", call. = FALSE)
    if (is.null(needs[[mod]]))
      message("streamPlan for ", mod, ": module has no stream needs on record; its streams are not checked.")
    keep <- vapply(labels, function(l) !is.null(.checkLabel(mod, l, depths, needs[[mod]])), logical(1))
    if (!any(keep))
      stop("streamPlan for ", mod, ": no stream left; check the labels, the depths (usable: ",
           paste(depthLabels, collapse = ", "), ") and drawChecks (", drawChecks, ").", call. = FALSE)
    out[[mod]] <- unname(labels[keep])
  }
  out
}
