# Niche overlap in environmental space (Broennimann et al. 2012 framework), same steps as Python:
# PCA of the available environment, kernel-smoothed occupancy on an R x R grid corrected by
# environment density, Schoener's D, equivalence and similarity tests.

#' PCA calibrated on the background of both ranges
#' @export
pca_env <- function(bg_all, variables, n = 2) {
  X <- as.matrix(bg_all[, variables])
  mu <- colMeans(X); sd <- sqrt(colMeans(sweep(X, 2, mu)^2)); sd[sd == 0] <- 1
  Z <- sweep(sweep(X, 2, mu), 2, sd, "/")
  ev <- eigen(stats::cov(Z), symmetric = TRUE)
  V <- ev$vectors[, 1:n, drop = FALSE]
  proj <- function(df) sweep(sweep(as.matrix(df[, variables]), 2, mu), 2, sd, "/") %*% V
  list(project = proj, explained = ev$values / sum(ev$values),
       loadings = matrix(V, dimnames = list(variables, paste0("PC", 1:n)), ncol = n))
}

#' Grid limits with 5 % padding
#' @export
grid2d <- function(scores, R = 100) {
  lo <- apply(scores, 2, min); hi <- apply(scores, 2, max); pad <- 0.05 * (hi - lo)
  list(lo = lo - pad, hi = hi + pad, R = R)
}

.hist2d <- function(pts, g) {
  edges <- function(j) seq(g$lo[j], g$hi[j], length.out = g$R + 1)
  bin <- function(v, e) { i <- findInterval(v, e, rightmost.closed = TRUE); i[v < e[1] | v > e[length(e)]] <- NA; i }
  i <- bin(pts[, 1], edges(1)); j <- bin(pts[, 2], edges(2))
  H <- matrix(0, g$R, g$R)
  ok <- !is.na(i) & !is.na(j)
  for (k in which(ok)) H[i[k], j[k]] <- H[i[k], j[k]] + 1
  H
}

#' Smoothed density on the grid, scaled to max 1
#' @export
grid_density <- function(pts, g, sigma = NULL) {
  if (is.null(sigma)) sigma <- max(1, g$R * 0.03)
  D <- gaussian_filter(.hist2d(pts, g), sigma)
  if (max(D) > 0) D / max(D) else D
}

#' Occupancy corrected for environment availability
#' @export
occupancy <- function(occ_scores, bg_scores, g, sigma = NULL) {
  zo <- grid_density(occ_scores, g, sigma); ze <- grid_density(bg_scores, g, sigma)
  z <- ifelse(ze > 1e-6, zo / ifelse(ze > 0, ze, 1), 0)
  if (max(z) > 0) z <- z / max(z)
  z[ze <= 1e-6] <- 0
  list(z = z, env = ze)
}

#' @export
schoener_d <- function(z1, z2) { p1 <- z1 / sum(z1); p2 <- z2 / sum(z2); 1 - 0.5 * sum(abs(p1 - p2)) }

#' D plus equivalence and similarity tests between two groups
#' @export
niche_overlap <- function(occ_a, occ_b, bg_a, bg_b, variables, R = 100, reps = 100, seed = 42) {
  pc <- pca_env(rbind(bg_a[, variables], bg_b[, variables]), variables)
  sa <- pc$project(occ_a); sb <- pc$project(occ_b); ba <- pc$project(bg_a); bb <- pc$project(bg_b)
  g <- grid2d(rbind(ba, bb, sa, sb), R)
  oa <- occupancy(sa, ba, g); ob <- occupancy(sb, bb, g)
  D <- schoener_d(oa$z, ob$z)
  set.seed(seed)
  pooled <- rbind(sa, sb)
  eq <- replicate(reps, { p <- sample(nrow(pooled))
    schoener_d(occupancy(pooled[p[seq_len(nrow(sa))], , drop = FALSE], ba, g)$z,
               occupancy(pooled[p[-seq_len(nrow(sa))], , drop = FALSE], bb, g)$z) })
  sim <- replicate(reps, { shift <- bb[sample.int(nrow(bb), 1), ] - colMeans(sb)
    schoener_d(oa$z, occupancy(sweep(sb, 2, shift, "+"), bb, g)$z) })
  res <- list(D = D, equivalence_p_lower = mean(eq <= D), similarity_p_greater = mean(sim >= D),
              similarity_p_lower = mean(sim <= D), PC1_explained = pc$explained[1], PC2_explained = pc$explained[2],
              env_overlap_cells = sum(oa$env > 1e-6 & ob$env > 1e-6) / sum(oa$env > 1e-6 | ob$env > 1e-6))
  list(result = res, loadings = pc$loadings)
}

#' Gaussian filter identical to scipy.ndimage.gaussian_filter (mode "reflect", truncate 4)
#' @export
gaussian_filter <- function(m, sigma, truncate = 4) {
  if (sigma <= 0) return(m)
  rad <- as.integer(truncate * sigma + 0.5)
  k <- exp(-0.5 * ((-rad:rad) / sigma)^2); k <- k / sum(k)
  reflect_idx <- function(n) { i <- (1 - rad):(n + rad); j <- (i - 1) %% (2 * n); ifelse(j < n, j + 1, 2 * n - j) }
  filt1 <- function(v) { n <- length(v); ext <- v[reflect_idx(n)]; out <- numeric(n)
    for (s in seq_along(k)) out <- out + k[s] * ext[s:(s + n - 1)]; out }
  m <- t(apply(m, 1, filt1))
  apply(m, 2, filt1)
}
