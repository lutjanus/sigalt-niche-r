two_clusters <- function(seed = 0) {
  set.seed(seed)
  a <- cbind(rnorm(80, -2, .4), rnorm(80, 0, .4), rnorm(80, 0, .4))
  b <- cbind(rnorm(80, 2, .4), rnorm(80, .5, .4), rnorm(80, 0, .4))
  df <- as.data.frame(rbind(a, b)); names(df) <- c("t", "c", "n"); df$group <- rep(c("A", "B"), each = 80)
  bg <- as.data.frame(matrix(runif(12000, -4, 4), ncol = 3)); names(bg) <- c("t", "c", "n")
  list(df = df, bg = bg)
}

test_that("ellipsoid basics", {
  set.seed(1)
  X <- as.data.frame(MASS::mvrnorm(5000, c(0, 0), diag(c(1, 4)))); names(X) <- c("x", "y")
  e <- fit_ellipsoid(X, c("x", "y"), level = 0.95)
  expect_lt(abs(mean(ellipsoid_inside(e, X)) - 0.95), 0.03)
  expect_equal(ellipsoid_volume(e), pi * 1 * 2 * 5.991, tolerance = 0.1)
  expect_gt(ellipsoid_suitability(e, matrix(c(0, 0), 1)), ellipsoid_suitability(e, matrix(c(3, 0), 1)))
})

test_that("variable selection, groups and overlap", {
  d <- two_clusters()
  t <- select_variables(d$df, d$bg, c("t", "c", "n"), dims = 2:3, n_partitions = 3, n_boot = 50)
  expect_equal(nrow(t), 4)
  expect_true(all(c("auc", "omission", "meets_criteria") %in% names(t)))
  g <- group_ellipsoids(d$df, c("t", "c"), "group")
  expect_lt(overlap_mc(g, 50000)$jaccard[1], 0.05)
  single <- fit_ellipsoid(d$df, c("t", "c"), robust = FALSE)
  expect_lt(abs(single$center[1]), 0.5)
})

test_that("hypervolume shows the gap with a smaller bandwidth", {
  d <- two_clusters()$df
  hv <- fit_hypervolume(d, c("t", "c"), bw_factor = 0.5)
  a <- colMeans(d[d$group == "A", c("t", "c")]); b <- colMeans(d[d$group == "B", c("t", "c")])
  pr <- density_profile(hv, a, b)
  expect_true(pr$inside[1] && pr$inside[101] && !pr$inside[51])
  ha <- fit_hypervolume(d[d$group == "A", ], c("t", "c"))
  expect_equal(hv_overlap(ha, ha)$jaccard, 1)
})

test_that("Broennimann overlap", {
  set.seed(2)
  mk <- function(n, m, s) { x <- as.data.frame(cbind(rnorm(n, m[1], s), rnorm(n, m[2], s), rnorm(n, m[3], s))); names(x) <- c("v1", "v2", "v3"); x }
  bg_a <- mk(2000, c(0, 0, 0), 1); bg_b <- mk(2000, c(.5, 0, 0), 1); occ_a <- mk(100, c(1, 0, 0), .3)
  same <- niche_overlap(occ_a, occ_a, bg_a, bg_a, c("v1", "v2", "v3"), reps = 20)
  expect_equal(same$result$D, 1)
  diff <- niche_overlap(occ_a, mk(100, c(-1.5, 0, 0), .3), bg_a, bg_b, c("v1", "v2", "v3"), reps = 30)
  expect_lt(diff$result$D, 0.2); expect_lt(diff$result$equivalence_p_lower, 0.05)
  expect_equal(dim(diff$loadings), c(3, 2))
})
