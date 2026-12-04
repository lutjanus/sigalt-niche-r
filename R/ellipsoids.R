# Ellipsoid niche models (ntbox / ellipsenm / NicheA style), same calculations as Python.
# The ellipsoid is a robust Minimum Covariance Determinant estimate (robustbase::covMcd,
# the same FAST-MCD algorithm as scikit-learn's MinCovDet) containing a proportion `level`
# of occurrences; suitability = exp(-D^2 / 2) with D the Mahalanobis distance.

#' Fit an ellipsoid to occurrences in environmental space
#' @export
fit_ellipsoid <- function(df, variables, level = 0.975, robust = TRUE, seed = 42) {
  X <- as.matrix(df[, variables, drop = FALSE])
  if (robust && nrow(X) > length(variables) + 2) {
    support <- min(max(level, (nrow(X) + length(variables) + 1) / (2 * nrow(X))), 1)
    set.seed(seed)
    m <- robustbase::covMcd(X, alpha = support)
    center <- m$center; cov <- m$cov
  } else {
    center <- colMeans(X); cov <- stats::cov(X)
  }
  structure(list(variables = variables, center = unname(center), cov = unname(as.matrix(cov)), level = level),
            class = "niche_ellipsoid")
}

#' @export
ellipsoid_radius2 <- function(e) stats::qchisq(e$level, length(e$variables))

#' Squared Mahalanobis distance to the ellipsoid centre
#' @export
ellipsoid_mahalanobis2 <- function(e, X) {
  Z <- sweep(as.matrix(X), 2, e$center)
  rowSums((Z %*% MASS::ginv(e$cov)) * Z)
}

#' @export
ellipsoid_suitability <- function(e, X) exp(-0.5 * ellipsoid_mahalanobis2(e, X))

#' @export
ellipsoid_inside <- function(e, X) ellipsoid_mahalanobis2(e, X) <= ellipsoid_radius2(e)

#' Volume of the ellipsoid at its level
#' @export
ellipsoid_volume <- function(e) {
  d <- length(e$variables)
  exp((d / 2) * log(pi) - lgamma(d / 2 + 1) + 0.5 * determinant(e$cov, logarithm = TRUE)$modulus[1] +
        (d / 2) * log(ellipsoid_radius2(e)))
}

#' Semi-axis lengths and directions
#' @export
ellipsoid_axes <- function(e) {
  ev <- eigen(e$cov, symmetric = TRUE)
  list(lengths = sqrt(ev$values * ellipsoid_radius2(e)), vectors = ev$vectors)
}

#' All combinations of `dims` variables whose pairwise |r| < max_r
#' @export
low_correlation_sets <- function(df, variables, dims = 3:5, max_r = 0.85) {
  cm <- abs(stats::cor(df[, variables]))
  out <- list()
  for (d in dims) {
    if (d > length(variables)) next
    for (cb in utils::combn(variables, d, simplify = FALSE)) {
      sub <- cm[cb, cb]
      if (all(sub[upper.tri(sub)] < max_r)) out[[length(out) + 1]] <- cb
    }
  }
  out
}

#' Score every low-correlation combination (ntbox rule: significant pROC in all
#' partitions, omission <= E, then highest AUC)
#' @export
select_variables <- function(pres, bg, variables, dims = 3:5, max_r = 0.85, n_partitions = 5, train_frac = 0.7,
                             level = 0.975, E = 0.05, n_boot = 200, seed = 42) {
  set.seed(seed)
  parts <- replicate(n_partitions, sample(nrow(pres)), simplify = FALSE)
  ntr <- round(train_frac * nrow(pres))
  rows <- lapply(low_correlation_sets(bg, variables, dims, max_r), function(cb) {
    r <- do.call(rbind, lapply(parts, function(idx) {
      tr <- pres[idx[1:ntr], ]; te <- pres[idx[-(1:ntr)], ]
      e <- fit_ellipsoid(tr, cb, level)
      s_te <- ellipsoid_suitability(e, te[, cb]); s_bg <- ellipsoid_suitability(e, bg[, cb])
      pr <- partial_roc(s_te, s_bg, E, n_boot = n_boot)
      data.frame(auc = auc(s_te, s_bg), proc_ratio = pr[["ratio"]], proc_p = pr[["p"]],
                 omission = mean(!ellipsoid_inside(e, te[, cb])), prevalence = mean(ellipsoid_inside(e, bg[, cb])))
    }))
    data.frame(variables = paste(cb, collapse = "+"), n_vars = length(cb), auc = mean(r$auc),
               proc_ratio = mean(r$proc_ratio), proc_sig_all = all(r$proc_p < 0.05),
               omission = mean(r$omission), prevalence = mean(r$prevalence))
  })
  t <- do.call(rbind, rows)
  if (is.null(t)) return(data.frame())
  t$meets_criteria <- t$proc_sig_all & t$omission <= E
  t <- t[order(-t$meets_criteria, -t$auc), ]
  rownames(t) <- NULL
  t
}

#' One ellipsoid per group (region, lineage, cluster)
#' @export
group_ellipsoids <- function(pres, variables, group_col, level = 0.975, min_n = NULL) {
  if (is.null(min_n)) min_n <- length(variables) + 2
  g <- split(pres, pres[[group_col]])
  g <- g[vapply(g, nrow, 1L) >= min_n]
  lapply(g, fit_ellipsoid, variables = variables, level = level)
}

#' Pairwise volumetric overlap of ellipsoids by Monte Carlo
#' @export
overlap_mc <- function(ells, n = 200000, seed = 42) {
  set.seed(seed)
  lims <- lapply(ells, function(e) { ax <- ellipsoid_axes(e); ext <- sqrt(rowSums(sweep(ax$vectors, 2, ax$lengths, "*")^2))
                                     rbind(e$center - ext, e$center + ext) })
  lo <- apply(do.call(rbind, lapply(lims, `[`, 1, )), 2, min); hi <- apply(do.call(rbind, lapply(lims, `[`, 2, )), 2, max)
  U <- sapply(seq_along(lo), function(j) stats::runif(n, lo[j], hi[j]))
  box <- prod(hi - lo)
  ins <- lapply(ells, function(e) ellipsoid_inside(e, U))
  pairs <- utils::combn(names(ells), 2, simplify = FALSE)
  do.call(rbind, lapply(pairs, function(p) {
    A <- ins[[p[1]]]; B <- ins[[p[2]]]; inter <- sum(A & B); uni <- sum(A | B)
    data.frame(a = p[1], b = p[2], jaccard = if (uni) inter / uni else 0,
               sorensen = if (sum(A) + sum(B)) 2 * inter / (sum(A) + sum(B)) else 0,
               a_in_b = if (sum(A)) inter / sum(A) else 0, b_in_a = if (sum(B)) inter / sum(B) else 0,
               vol_a_mc = mean(A) * box, vol_b_mc = mean(B) * box)
  }))
}

#' z-scores of all tables using mean and SD (population) of `ref`, e.g. the background of M
#' @export
standardize <- function(ref, ...) {
  mu <- colMeans(ref); sd <- sqrt(colMeans(sweep(ref, 2, mu)^2)); sd[sd == 0] <- 1
  lapply(list(ref, ...), function(d) as.data.frame(sweep(sweep(as.matrix(d[, names(ref)]), 2, mu), 2, sd, "/")))
}
