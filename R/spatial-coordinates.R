# Split a ";"-separated cell into trimmed, non-empty tokens.
.splitSemi <- function(x) {
  if (length(x) == 0 || is.na(x)) return(character())
  tok <- trimws(strsplit(as.character(x), ";", fixed = TRUE)[[1]])
  tok[nzchar(tok)]
}

#' Local coordinates (metres, east/north of the grid centre) of sampling points
#' on a regular grid. `layout` is one row (list or 1-row data.frame) describing
#' the grid; `points` are point numbers or centre labels. Returns a data.frame
#' with `point` (as given), `grid_point`, `x_m`, `y_m`.
#' @export
gridCoordinates <- function(layout, points) {
  lay <- as.list(layout)
  oneOf <- function(name, allowed) {
    v <- lay[[name]]
    if (length(v) != 1 || is.na(v) || !v %in% allowed)
      stop("gridCoordinates: ", name, " '", paste(v, collapse = ","), "' is not one of: ",
           paste(allowed, collapse = ", "), call. = FALSE)
    v
  }
  numbering <- oneOf("numbering", c("snake", "rowwise"))
  corner <- oneOf("start_corner", c("top-left", "top-right", "bottom-left", "bottom-right"))
  ref <- oneOf("bearing_ref", c("magnetic", "true"))
  oneNum <- function(name) {
    v <- lay[[name]]
    if (length(v) != 1 || !is.numeric(v) || !is.finite(v))
      stop("gridCoordinates: ", name, " must be one finite number", call. = FALSE)
    v
  }
  ncol <- oneNum("ncol"); nrow <- oneNum("nrow")
  for (nm in c("ncol", "nrow"))
    if (lay[[nm]] < 1 || lay[[nm]] != round(lay[[nm]]))
      stop("gridCoordinates: ", nm, " must be a positive integer", call. = FALSE)
  for (nm in c("spacing_m", "edge_w_m", "edge_e_m", "edge_n_m", "edge_s_m",
               "bearing_cols_deg", "bearing_rows_deg",
               if (ref == "magnetic") "declination_deg"))
    oneNum(nm)
  missingPts <- suppressWarnings(as.integer(.splitSemi(lay$missing_points)))
  labels <- .splitSemi(lay$centre_labels)
  centre <- suppressWarnings(as.integer(lay$centre_point))

  pts <- trimws(as.character(points))
  n <- rep(NA_integer_, length(pts))
  for (k in seq_along(pts)) {
    p <- pts[k]
    if (grepl("^[0-9]+$", p)) {
      n[k] <- as.integer(p)
    } else if (p %in% labels) {
      if (is.na(centre))
        stop("gridCoordinates: '", p, "' needs a centre point but the layout has none",
             call. = FALSE)
      n[k] <- centre
    } else {
      stop("gridCoordinates: cannot read point '", p, "'", call. = FALSE)
    }
    if (n[k] < 1 || n[k] > ncol * nrow)
      stop("gridCoordinates: point ", n[k], " is outside the grid (1 to ", ncol * nrow, ")",
           call. = FALSE)
    if (n[k] %in% missingPts)
      stop("gridCoordinates: point ", n[k], " is listed as missing in the layout",
           call. = FALSE)
  }

  j <- (n - 1) %/% ncol; i <- (n - 1) %% ncol
  if (numbering == "snake") i <- ifelse(j %% 2 == 1, ncol - 1 - i, i)
  if (grepl("right", corner)) i <- ncol - 1 - i
  if (grepl("bottom", corner)) j <- nrow - 1 - j
  sy <- if (is.na(lay$spacing_y_m)) lay$spacing_m else lay$spacing_y_m
  u <- lay$edge_w_m + i * lay$spacing_m -
    (lay$edge_w_m + (ncol - 1) * lay$spacing_m + lay$edge_e_m) / 2
  v <- lay$edge_n_m + j * sy - (lay$edge_n_m + (nrow - 1) * sy + lay$edge_s_m) / 2
  d <- if (ref == "magnetic") lay$declination_deg else 0
  bc <- (lay$bearing_cols_deg + d) * pi / 180
  br <- (lay$bearing_rows_deg + d) * pi / 180
  data.frame(point = as.character(points), grid_point = n,
             x_m = u * sin(bc) + v * sin(br), y_m = u * cos(bc) + v * cos(br),
             stringsAsFactors = FALSE)
}

#' Euclidean distances between all unordered sample pairs within each site.
#' `coords` has `sampleId`, `site`, `x_m`, `y_m`. Returns `idA`, `idB`, `site`,
#' `distance` with `idA < idB`; zero distances are kept. Distances are rounded
#' to 1e-6 m so equal spacings on rotated grids compare equal.
#' @export
withinSiteDistances <- function(coords) {
  parts <- lapply(split(coords, coords$site), function(s) {
    if (nrow(s) < 2) return(NULL)
    s <- s[order(s$sampleId), ]
    ij <- utils::combn(nrow(s), 2)
    data.frame(idA = as.character(s$sampleId[ij[1, ]]),
               idB = as.character(s$sampleId[ij[2, ]]),
               site = as.character(s$site[1]),
               distance = round(sqrt((s$x_m[ij[1, ]] - s$x_m[ij[2, ]])^2 +
                                     (s$y_m[ij[1, ]] - s$y_m[ij[2, ]])^2), 6),
               stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, parts)
  if (is.null(out))
    out <- data.frame(idA = character(), idB = character(), site = character(),
                      distance = numeric())
  rownames(out) <- NULL
  out
}
