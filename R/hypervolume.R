# Gaussian kernel hypervolumes: a non-convex niche that can show several cores and gaps.
# Per-axis Silverman bandwidth x factor; the boundary encloses `quantile` of the mass.

#' Silverman bandwidth per axis (SD with n - 1)
#' @export
silverman <- function(X) {
  n <- nrow(X); d <- ncol(X)
  apply(X, 2, stats::sd) * (4 / ((d + 2) * n))^(1 / (d + 4))
}

#' Fit a Gaussian hypervolume
#' @export
fit_hypervolume <- function(df, variables, bw_factor = 1, quantile = 0.95, n_mc = 20000, seed = 42) {
  X <- as.matrix(df[, variables, drop = FALSE])
  hv <- structure(list(data = X, bw = silverman(X) * bw_factor, level = NA, variables = variables), class = "hypervolume_kde")
  set.seed(seed)
  S <- X[sample.int(nrow(X), n_mc, replace = TRUE), , drop = FALSE] + sweep(matrix(stats::rnorm(n_mc * ncol(X)), n_mc), 2, hv$bw, "*")
  hv$level <- unname(stats::quantile(hv_density(hv, S), 1 - quantile, type = 7))
  hv
}

#' Kernel density at points P
#' @export
hv_density <- function(hv, P, chunk = 2000) {
  P <- as.matrix(P); X <- hv$data; bw <- hv$bw
  norm <- nrow(X) * prod(bw) * (2 * pi)^(ncol(X) / 2)
  out <- numeric(nrow(P))
  for (s in seq(1, nrow(P), by = chunk)) {
    i <- s:min(nrow(P), s + chunk - 1)
    acc <- matrix(0, length(i), nrow(X))
    for (j in seq_len(ncol(X))) acc <- acc + outer(P[i, j], X[, j], "-")^2 / bw[j]^2
    out[i] <- rowSums(exp(-0.5 * acc)) / norm
  }
  out
}

#' @export
hv_contains <- function(hv, P) hv_density(hv, P) >= hv$level

#' @export
hv_bounds <- function(hv, pad = 3) rbind(apply(hv$data, 2, min) - pad * hv$bw, apply(hv$data, 2, max) + pad * hv$bw)

#' Volume by Monte Carlo
#' @export
hv_volume <- function(hv, n = 100000, seed = 42) {
  b <- hv_bounds(hv); set.seed(seed)
  U <- sapply(seq_len(ncol(b)), function(j) stats::runif(n, b[1, j], b[2, j]))
  mean(hv_contains(hv, U)) * prod(b[2, ] - b[1, ])
}

#' Overlap of two hypervolumes (Jaccard, Sorensen, shared fractions)
#' @export
hv_overlap <- function(a, b, n = 100000, seed = 42) {
  ba <- hv_bounds(a); bb <- hv_bounds(b)
  lo <- pmin(ba[1, ], bb[1, ]); hi <- pmax(ba[2, ], bb[2, ])
  set.seed(seed)
  U <- sapply(seq_along(lo), function(j) stats::runif(n, lo[j], hi[j]))
  A <- hv_contains(a, U); B <- hv_contains(b, U); inter <- sum(A & B); uni <- sum(A | B)
  list(jaccard = if (uni) inter / uni else 0, sorensen = if (sum(A) + sum(B)) 2 * inter / (sum(A) + sum(B)) else 0,
       a_in_b = if (sum(A)) inter / sum(A) else 0, b_in_a = if (sum(B)) inter / sum(B) else 0,
       vol_a = mean(A) * prod(hi - lo), vol_b = mean(B) * prod(hi - lo))
}

#' Density along the segment between two points (a dip below the level = a gap)
#' @export
density_profile <- function(hv, p0, p1, n = 101) {
  t <- seq(0, 1, length.out = n)
  P <- outer(t, unlist(p1) - unlist(p0)) + matrix(unlist(p0), n, length(p0), byrow = TRUE)
  d <- hv_density(hv, P)
  data.frame(t = t, density = d, inside = d >= hv$level)
}

#' Does a group separate from the rest as the bandwidth shrinks?
#' @export
bandwidth_sensitivity <- function(df, variables, groups_col, factors = c(1, 0.75, 0.5), quantile = 0.95) {
  rows <- list()
  for (f in factors) {
    g <- split(df, df[[groups_col]]); g <- g[vapply(g, nrow, 1L) > length(variables) + 1]
    hvs <- lapply(g, fit_hypervolume, variables = variables, bw_factor = f, quantile = quantile)
    for (p in utils::combn(names(hvs), 2, simplify = FALSE))
      rows[[length(rows) + 1]] <- data.frame(bw_factor = f, a = p[1], b = p[2], hv_overlap(hvs[[p[1]]], hvs[[p[2]]], 50000))
  }
  do.call(rbind, rows)
}
