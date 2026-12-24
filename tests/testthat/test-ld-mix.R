# Two-population genotypes with different allele frequencies and some LD:
# SNPs share a latent haplotype-like factor so they are correlated.
.sim_pop_genotypes <- function(n, base_af, seed) {
  set.seed(seed)
  m <- length(base_af)
  latent <- matrix(stats::rnorm(n * 2), n, 2)
  load <- matrix(stats::runif(m * 2, -1, 1), 2, m)
  z <- latent %*% load + matrix(stats::rnorm(n * m), n, m)
  # Two alleles per person, each with frequency base_af through a probit-like threshold.
  g <- matrix(0L, n, m)
  for (allele in 1:2) {
    u <- z + matrix(stats::rnorm(n * m, sd = 0.5), n, m)
    # One threshold per SNP, at that SNP's own (1 - af) quantile.
    thr <- vapply(seq_len(m), function(j) stats::quantile(u[, j], 1 - base_af[j], names = FALSE), numeric(1))
    g <- g + sweep(u, 2, thr, `>`)
  }
  storage.mode(g) <- "double"
  g
}

# Population moments with denominator n, matching the pooled-variance identity.
.pop_moments <- function(G) {
  mu <- colMeans(G)
  v <- colMeans(sweep(G, 2, mu)^2)
  list(R = stats::cor(G), af = mu / 2, var = v)
}

.rand_cor <- function(p, seed) {
  set.seed(seed)
  A <- matrix(stats::rnorm(p * (p + 3)), p)
  stats::cov2cor(tcrossprod(A))
}

test_that("linear is the weighted average of the LD matrices", {
  R1 <- .rand_cor(5, 1); R2 <- .rand_cor(5, 2)
  expect_equal(mix_ld_block(list(R1, R2), w = c(0.3, 0.7)), 0.3 * R1 + 0.7 * R2)
})

test_that("full reproduces the correlation of genotypes pooled across populations", {
  G1 <- .sim_pop_genotypes(400, c(0.10, 0.30, 0.50, 0.20, 0.40, 0.15), seed = 11)
  G2 <- .sim_pop_genotypes(250, c(0.45, 0.05, 0.25, 0.60, 0.10, 0.35), seed = 12)
  m1 <- .pop_moments(G1); m2 <- .pop_moments(G2)
  w <- c(400, 250) / 650
  # The simulator hits its target frequencies, so the two populations really differ.
  expect_equal(m1$af, c(0.10, 0.30, 0.50, 0.20, 0.40, 0.15), tolerance = 0.02)
  expect_equal(m2$af, c(0.45, 0.05, 0.25, 0.60, 0.10, 0.35), tolerance = 0.02)

  pooled <- stats::cor(rbind(G1, G2))
  full <- mix_ld_block(list(m1$R, m2$R), list(m1$af, m2$af), w, "full",
    geno_var_list = list(m1$var, m2$var))
  expect_equal(full, pooled, tolerance = 1e-12)

  # Without the between term (or on the correlation scale) it is not the pooled LD.
  cov <- mix_ld_block(list(m1$R, m2$R), list(m1$af, m2$af), w, "cov",
    geno_var_list = list(m1$var, m2$var))
  lin <- mix_ld_block(list(m1$R, m2$R), w = w, method = "linear")
  expect_gt(max(abs(cov - pooled)), 1e-3)
  expect_gt(max(abs(lin - pooled)), 1e-3)
})

test_that("with one population, cov and full return its LD matrix", {
  R <- .rand_cor(4, 3); af <- c(0.1, 0.3, 0.5, 0.2)
  expect_equal(mix_ld_block(list(R), list(af), 1, "cov"), R)
  expect_equal(mix_ld_block(list(R), list(af), 1, "full"), R)
})

test_that("identical allele frequencies: full equals cov equals linear", {
  R1 <- .rand_cor(5, 4); R2 <- .rand_cor(5, 5)
  af <- c(0.05, 0.2, 0.35, 0.5, 0.15)
  lin <- mix_ld_block(list(R1, R2), w = c(0.4, 0.6))
  cov <- mix_ld_block(list(R1, R2), list(af, af), c(0.4, 0.6), "cov")
  full <- mix_ld_block(list(R1, R2), list(af, af), c(0.4, 0.6), "full")
  expect_equal(cov, lin, tolerance = 1e-12)
  expect_equal(full, cov, tolerance = 1e-12)
})

test_that("cov differs from linear when SNP variances differ across populations", {
  R1 <- .rand_cor(4, 6); R2 <- .rand_cor(4, 7)
  lin <- mix_ld_block(list(R1, R2), w = c(0.5, 0.5))
  cov <- mix_ld_block(list(R1, R2), list(c(0.05, 0.4, 0.2, 0.5), c(0.45, 0.1, 0.3, 0.02)),
    c(0.5, 0.5), "cov")
  expect_gt(max(abs(cov - lin)), 1e-3)
  expect_equal(diag(cov), rep(1, 4))
})

test_that("flipping a SNP's coded allele in every population flips its row and column", {
  R1 <- .rand_cor(5, 8); R2 <- .rand_cor(5, 9)
  af1 <- c(0.1, 0.3, 0.5, 0.2, 0.4); af2 <- c(0.45, 0.05, 0.25, 0.6, 0.1)
  flip <- c(1, -1, 1, -1, 1); F <- tcrossprod(flip)
  af_flip <- function(a) ifelse(flip < 0, 1 - a, a)
  for (m in c("linear", "cov", "full")) {
    base <- mix_ld_block(list(R1, R2), list(af1, af2), c(0.3, 0.7), m)
    flipped <- mix_ld_block(list(R1 * F, R2 * F), list(af_flip(af1), af_flip(af2)), c(0.3, 0.7), m)
    expect_equal(flipped, base * F, tolerance = 1e-12, info = m)
  }
})

test_that("mixed matrices stay positive semi-definite with unit diagonal", {
  R1 <- .rand_cor(30, 10); R2 <- .rand_cor(30, 11); R3 <- .rand_cor(30, 12)
  set.seed(13)
  afs <- replicate(3, stats::runif(30, 0.01, 0.99), simplify = FALSE)
  for (m in c("linear", "cov", "full")) {
    M <- mix_ld_block(list(R1, R2, R3), afs, c(0.2, 0.5, 0.3), m)
    expect_equal(diag(M), rep(1, 30), info = m)
    expect_equal(M, t(M), info = m)
    expect_gt(min(eigen(M, symmetric = TRUE, only.values = TRUE)$values), -1e-10)
  }
})

test_that("zero weight drops a population entirely", {
  R1 <- .rand_cor(4, 14); R2 <- .rand_cor(4, 15)
  af1 <- c(0.1, 0.3, 0.5, 0.2); af2 <- c(0.45, 0.05, 0.25, 0.6)
  for (m in c("cov", "full")) {
    expect_equal(mix_ld_block(list(R1, R2), list(af1, af2), c(1, 0), m), R1, info = m)
  }
})

test_that("dimnames come from the first matrix", {
  R <- .rand_cor(3, 16); dimnames(R) <- list(c("a", "b", "c"), c("a", "b", "c"))
  M <- mix_ld_block(list(R, R), list(c(.1, .2, .3), c(.3, .2, .1)), c(.5, .5), "full")
  expect_identical(dimnames(M), dimnames(R))
})

test_that("mix_ld_block validates its inputs", {
  R <- .rand_cor(3, 17); af <- c(0.1, 0.2, 0.3)
  expect_error(mix_ld_block(list(R, R), w = c(0.5, 0.6)), "must sum to 1")
  expect_error(mix_ld_block(list(R, R), w = c(1.5, -0.5)), "must be non-negative")
  expect_error(mix_ld_block(list(R, R), w = 1), "2 mixing proportions")
  expect_error(mix_ld_block(list(R, R[1:2, 1:2]), w = c(0.5, 0.5)), "3 x 3")
  expect_error(mix_ld_block(list(R, R), w = c(0.5, 0.5), method = "cov"), "af_list")
  expect_error(mix_ld_block(list(R, R), list(af, c(0.1, 1.2, 0.3)), c(0.5, 0.5), "full"), "\\[0, 1\\]")
  expect_error(mix_ld_block(list(R, R), list(af, af), c(0.5, 0.5), "full",
    geno_var_list = list(c(1, 1, 1))), "2 variance vectors")
  expect_error(mix_ld_block(list(R, R), list(af, af), c(0.5, 0.5), "full",
    geno_var_list = list(c(1, Inf, 1), c(1, 1, 1))), "finite")
  expect_error(mix_ld_block(list(R, R), list(c(0, .2, .3), c(1, .2, .3)), c(.5, .5), "cov"),
    "zero pooled variance")
  expect_error(mix_ld_block(list(R, R), w = c(0.5, 0.5), method = "bogus"))
})

test_that("full matches a value computed by hand from the default HWE variances", {
  # Two SNPs, two populations, w = (0.5, 0.5). Written out term by term so a
  # wrong variance scale (p(1-p), 4p(1-p)) or a wrong mean (p) would fail.
  R1 <- matrix(c(1, 0.3, 0.3, 1), 2); R2 <- matrix(c(1, 0.1, 0.1, 1), 2)
  p1 <- c(0.1, 0.4); p2 <- c(0.5, 0.2)
  v1 <- 2 * p1 * (1 - p1); v2 <- 2 * p2 * (1 - p2)
  mu1 <- 2 * p1; mu2 <- 2 * p2; mb <- (mu1 + mu2) / 2
  cov12 <- 0.5 * 0.3 * sqrt(v1[1] * v1[2]) + 0.5 * 0.1 * sqrt(v2[1] * v2[2]) +
    0.5 * (mu1[1] - mb[1]) * (mu1[2] - mb[2]) + 0.5 * (mu2[1] - mb[1]) * (mu2[2] - mb[2])
  var_pool <- 0.5 * v1 + 0.5 * v2 + 0.5 * (mu1 - mb)^2 + 0.5 * (mu2 - mb)^2
  expected <- cov12 / sqrt(var_pool[1] * var_pool[2])
  expect_equal(expected, -0.0339185, tolerance = 1e-6)
  M <- mix_ld_block(list(R1, R2), list(p1, p2), c(0.5, 0.5), "full")
  expect_equal(M[1, 2], expected, tolerance = 1e-12)

  cov12_within <- 0.5 * 0.3 * sqrt(v1[1] * v1[2]) + 0.5 * 0.1 * sqrt(v2[1] * v2[2])
  var_within <- 0.5 * v1 + 0.5 * v2
  M_cov <- mix_ld_block(list(R1, R2), list(p1, p2), c(0.5, 0.5), "cov")
  expect_equal(M_cov[1, 2], cov12_within / sqrt(prod(var_within)), tolerance = 1e-12)
})

test_that("the default variances are 2p(1-p)", {
  R1 <- .rand_cor(6, 21); R2 <- .rand_cor(6, 22)
  set.seed(23)
  af <- replicate(2, stats::runif(6, 0.02, 0.98), simplify = FALSE)
  hwe <- lapply(af, function(p) 2 * p * (1 - p))
  for (m in c("cov", "full")) {
    expect_equal(mix_ld_block(list(R1, R2), af, c(0.35, 0.65), m),
      mix_ld_block(list(R1, R2), af, c(0.35, 0.65), m, geno_var_list = hwe), tolerance = 1e-14, info = m)
  }
})

test_that("a SNP fixed for opposite alleles in two populations works under full", {
  # SNP 1 is all 0 in population 1 and all 2 in population 2; its LD rows are
  # placeholders (0) because the variance there is zero.
  set.seed(31)
  G1 <- cbind(0, .sim_pop_genotypes(300, c(0.2, 0.4), seed = 32))
  G2 <- cbind(2, .sim_pop_genotypes(300, c(0.5, 0.1), seed = 33))
  placeholder_cor <- function(G) {
    R <- suppressWarnings(stats::cor(G)); R[is.na(R)] <- 0; diag(R) <- 1; R
  }
  mom <- function(G) { mu <- colMeans(G); list(af = mu / 2, var = colMeans(sweep(G, 2, mu)^2)) }
  m1 <- mom(G1); m2 <- mom(G2)
  full <- mix_ld_block(list(placeholder_cor(G1), placeholder_cor(G2)), list(m1$af, m2$af), c(0.5, 0.5),
    "full", geno_var_list = list(m1$var, m2$var))
  expect_equal(full, stats::cor(rbind(G1, G2)), tolerance = 1e-12)
  # Without the between term the fixed SNP has no variance at all.
  expect_error(mix_ld_block(list(placeholder_cor(G1), placeholder_cor(G2)), list(m1$af, m2$af),
    c(0.5, 0.5), "cov", geno_var_list = list(m1$var, m2$var)), "zero pooled variance")
})

test_that("mix_ld_block rejects matrices that are not correlation matrices", {
  R <- .rand_cor(3, 41); af <- list(c(.1, .2, .3), c(.3, .2, .1))
  bad_sym <- R; bad_sym[1, 2] <- bad_sym[1, 2] + 0.1
  bad_diag <- R; diag(bad_diag) <- 2
  bad_range <- matrix(c(1, 2, 2, 1), 2)
  bad_inf <- R; bad_inf[1, 2] <- bad_inf[2, 1] <- Inf
  expect_error(mix_ld_block(list(R, bad_sym), w = c(.5, .5)), "not symmetric")
  expect_error(mix_ld_block(list(R, bad_diag), w = c(.5, .5)), "unit diagonal")
  expect_error(mix_ld_block(list(bad_range), w = 1), "outside \\[-1, 1\\]")
  expect_error(mix_ld_block(list(R, bad_inf), w = c(.5, .5)), "non-finite")
})

test_that("mix_ld_block requires the same SNPs in the same order when names are given", {
  R <- .rand_cor(3, 42); snps <- c("rs1", "rs2", "rs3")
  R1 <- R; dimnames(R1) <- list(snps, snps)
  R2 <- R[c(2, 1, 3), c(2, 1, 3)]; dimnames(R2) <- list(snps[c(2, 1, 3)], snps[c(2, 1, 3)])
  expect_error(mix_ld_block(list(R1, R2), w = c(.5, .5)), "different SNPs or SNP order")
  af_ok <- stats::setNames(c(.1, .2, .3), snps)
  af_bad <- stats::setNames(c(.1, .2, .3), snps[c(2, 1, 3)])
  expect_silent(mix_ld_block(list(R1, R1), list(af_ok, af_ok), c(.5, .5), "full"))
  expect_error(mix_ld_block(list(R1, R1), list(af_ok, af_bad), c(.5, .5), "full"), "names do not match")
})
