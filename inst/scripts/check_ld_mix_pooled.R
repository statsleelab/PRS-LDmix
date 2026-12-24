#!/usr/bin/env Rscript
# Checks mix_ld_block() against real 33KG genotypes. For each population pair
# and weight w, it pools individuals from the two populations in proportions
# (w, 1 - w) and compares each estimator with the LD of the pooled genotypes
# (the truth for a pooled, unadjusted sample).
#
# Estimators built from the sampled genotypes themselves:
#   plumbing_full_emp  full with sample variances; equal to the truth by
#                      construction, so it only tests the plumbing
#   linear             sum_k w_k R_k                     (current PRS-LDmix)
#   cov                within term on the covariance scale, HWE variances
#   full_hwe           cov + between term, HWE variances
# Estimators built from the stored panels (each population's `ldblk` and
# `af`, i.e. what PRS-CS would use; the panels use all of a population's
# individuals, weight its subpopulations, and are made positive definite):
#   panel_linear, panel_cov, panel_full
#
# Usage:
#   Rscript check_ld_mix_pooled.R <33kg_index.gz> <33kg_geno.gz> <33kg_pop_desc.txt> \
#     <panel_root> <chr> <out_dir> [pairs=EUR:AFR,EUR:ASN] [n_blocks=8] [weights=0.5,0.8] [seed=1]
# <panel_root> holds one aligned panel per population, e.g.
# genome_panels/fixed250kb/ldblk_1kg_eur33kg. w is the first population's share.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 6) {
  stop("Usage: Rscript check_ld_mix_pooled.R <index> <geno> <pop_desc> <panel_root> <chr> <out_dir> [pairs] [n_blocks] [weights] [seed]")
}
index_file <- args[[1]]; geno_file <- args[[2]]; pop_desc_file <- args[[3]]
panel_root <- args[[4]]; chr <- as.integer(args[[5]]); out_dir <- args[[6]]
pairs <- strsplit(strsplit(if (length(args) >= 7) args[[7]] else "EUR:AFR,EUR:ASN", ",")[[1]], ":")
n_blocks <- if (length(args) >= 8) as.integer(args[[8]]) else 8L
weights <- as.numeric(strsplit(if (length(args) >= 9) args[[9]] else "0.5,0.8", ",")[[1]])
seed <- if (length(args) >= 10) as.integer(args[[10]]) else 1L

suppressPackageStartupMessages(library(gauss))
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
pops <- unique(unlist(pairs))
panel_file <- function(pop) {
  file.path(panel_root, sprintf("ldblk_1kg_%s33kg", tolower(pop)), sprintf("ldblk_1kg_chr%d.hdf5", chr))
}

# Blocks: n_blocks blocks with >= 20 SNPs, spread evenly along the chromosome.
read_block_info <- function(pop) {
  h5 <- hdf5r::H5File$new(panel_file(pop), mode = "r"); on.exit(h5$close_all())
  bn <- grep("^blk_", names(h5), value = TRUE)
  bn <- bn[order(as.integer(sub("blk_", "", bn)))]
  info <- lapply(bn, function(b) {
    g <- h5[[b]]
    list(name = b, bp = g[["bp"]]$read(), a1 = g[["a1"]]$read(), a2 = g[["a2"]]$read(),
      start = g$attr_open("start_bp")$read(), end = g$attr_open("end_bp")$read())
  })
  stats::setNames(info, bn)
}
all_blocks <- read_block_info(pops[1])
eligible <- names(all_blocks)[vapply(all_blocks, function(b) length(b$bp) >= 20, logical(1))]
pick <- eligible[unique(round(seq(1, length(eligible), length.out = min(n_blocks, length(eligible)))))]
cat(sprintf("chr%d: %d of %d eligible blocks: %s\n", chr, length(pick), length(eligible), paste(pick, collapse = " ")))

read_panel_block <- function(pop, blk) {
  h5 <- hdf5r::H5File$new(panel_file(pop), mode = "r"); on.exit(h5$close_all())
  g <- h5[[blk]]
  key <- paste(g[["bp"]]$read(), g[["a1"]]$read(), g[["a2"]]$read())
  R <- g[["ldblk"]]$read(); dimnames(R) <- list(key, key)
  list(R = R, af = stats::setNames(as.numeric(g[["af"]]$read()), key))
}

read_geno <- function(pop, blk) {
  g <- readSuperPopGenotypes(chr, blk$start, blk$end, pop, index_file, geno_file, pop_desc_file,
    keep_bp = unique(as.integer(blk$bp)))
  pos <- match(paste(blk$bp, blk$a1, blk$a2), paste(g$snplist$bp, g$snplist$a1, g$snplist$a2))
  if (anyNA(pos)) stop(sprintf("%s: %d panel SNPs not in the reference.", pop, sum(is.na(pos))))
  G <- g$genotypes[, pos, drop = FALSE]
  storage.mode(G) <- "double"
  colnames(G) <- paste(blk$bp, blk$a1, blk$a2)
  G
}

moments <- function(G) {
  mu <- colMeans(G)
  list(R = stats::cor(G), af = mu / 2, var = colMeans(sweep(G, 2, mu)^2))
}

offdiag_err <- function(M, truth) {
  d <- (M - truth)[upper.tri(truth)]
  c(max_abs = max(abs(d)), rms = sqrt(mean(d^2)), n_pairs = length(d))
}

# Individuals: sampled once per (pair, weight) and reused for every block.
# Sizes: as many as possible with n1 / (n1 + n2) = w.
set.seed(seed)
n_ind <- vapply(pops, function(p) nrow(read_geno(p, all_blocks[[pick[1]]])), numeric(1))
designs <- list()
for (pr in pairs) for (w in weights) {
  N1 <- n_ind[[pr[1]]]; N2 <- n_ind[[pr[2]]]
  n1 <- min(N1, floor(N2 * w / (1 - w))); n2 <- round(n1 * (1 - w) / w)
  designs[[length(designs) + 1]] <- list(pair = pr, w_target = w, n1 = n1, n2 = n2,
    idx1 = sort(sample(N1, n1)), idx2 = sort(sample(N2, n2)))
}

rows <- list(); skipped <- list()
for (bn in pick) {
  blk <- all_blocks[[bn]]
  geno <- lapply(stats::setNames(pops, pops), read_geno, blk = blk)
  panel <- lapply(stats::setNames(pops, pops), read_panel_block, blk = bn)
  for (d in designs) {
    pr <- d$pair
    G1 <- geno[[pr[1]]][d$idx1, , drop = FALSE]; G2 <- geno[[pr[2]]][d$idx2, , drop = FALSE]
    keep <- colSums(is.na(G1)) == 0 & colSums(is.na(G2)) == 0 &
      apply(G1, 2, stats::var) > 0 & apply(G2, 2, stats::var) > 0
    label <- sprintf("%s w=%.2f %s", paste(pr, collapse = "+"), d$w_target, bn)
    if (sum(keep) < 2) {
      skipped[[length(skipped) + 1]] <- data.frame(design = label, m_kept = sum(keep))
      cat(label, ": skipped, fewer than 2 SNPs left\n")
      next
    }
    G1 <- G1[, keep, drop = FALSE]; G2 <- G2[, keep, drop = FALSE]
    m1 <- moments(G1); m2 <- moments(G2)
    truth <- stats::cor(rbind(G1, G2))
    w <- c(d$n1, d$n2) / (d$n1 + d$n2)
    R <- list(m1$R, m2$R); af <- list(m1$af, m2$af)
    snps <- colnames(G1)
    PR <- lapply(pr, function(p) panel[[p]]$R[snps, snps])
    PA <- lapply(pr, function(p) panel[[p]]$af[snps])
    est <- list(
      plumbing_full_emp = mix_ld_block(R, af, w, "full", geno_var_list = list(m1$var, m2$var)),
      linear = mix_ld_block(R, w = w, method = "linear"),
      cov = mix_ld_block(R, af, w, "cov"),
      full_hwe = mix_ld_block(R, af, w, "full"),
      panel_linear = mix_ld_block(PR, w = w, method = "linear"),
      panel_cov = mix_ld_block(PR, PA, w, "cov"),
      panel_full = mix_ld_block(PR, PA, w, "full")
    )
    for (nm in names(est)) {
      e <- offdiag_err(est[[nm]], truth)
      rows[[length(rows) + 1]] <- data.frame(pair = paste(pr, collapse = "+"), w = round(w[1], 4),
        n1 = d$n1, n2 = d$n2, block = bn, m_snps = sum(keep), m_dropped = length(keep) - sum(keep),
        max_abs_af_diff = max(abs(m1$af - m2$af)), panel_vs_sample_af_max = max(abs(PA[[1]] - m1$af)),
        method = nm, max_abs_err = e[["max_abs"]], rms_err = e[["rms"]], n_pairs = e[["n_pairs"]])
    }
    cat(sprintf("%s: n=%d+%d, %d SNPs\n", label, d$n1, d$n2, sum(keep)))
  }
}
res <- do.call(rbind, rows)
utils::write.table(res, file.path(out_dir, "ld_mix_pooled_check.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
if (length(skipped)) utils::write.table(do.call(rbind, skipped), file.path(out_dir, "skipped_blocks.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE)

cat("\nError vs pooled-genotype LD (off-diagonal): worst block / mean over blocks\n")
lv <- c("plumbing_full_emp", "linear", "cov", "full_hwe", "panel_linear", "panel_cov", "panel_full")
worst <- stats::aggregate(cbind(max_abs_err, rms_err) ~ pair + w + method, res, max)
avg <- stats::aggregate(cbind(mean_rms = rms_err) ~ pair + w + method, res, mean)
summ <- merge(worst, avg)
summ$method <- factor(summ$method, lv)
print(summ[order(summ$pair, summ$w, summ$method), ], row.names = FALSE, digits = 3)

# Pass conditions: every design evaluated at least one block, every error is
# finite, and the plumbing check is exact.
n_eval <- stats::aggregate(block ~ pair + w, res[res$method == "linear", ], length)
ok <- nrow(n_eval) == length(designs) && all(n_eval$block >= 1) &&
  all(is.finite(res$max_abs_err)) && all(res$n_pairs >= 1) &&
  all(res$max_abs_err[res$method == "plumbing_full_emp"] < 1e-8)
cat(sprintf("\nBlocks evaluated per design: %s\n", paste(n_eval$block, collapse = ", ")))
cat(sprintf("Skipped (fewer than 2 SNPs): %d\n", length(skipped)))
cat(sprintf("Checks passed (all designs evaluated, finite errors, plumbing exact): %s\n", ok))
quit(status = if (ok) 0 else 1)
