#!/usr/bin/env Rscript
# Checks mix_ld_block() against real 33KG genotypes. For each population pair
# and a few blocks of an existing panel, it pools equal numbers of individuals
# from the two populations (w = 0.5) and compares each estimator with the
# correlation of the pooled genotypes (the truth for a pooled sample):
#   linear    sum_k w_k R_k                                  (current PRS-LDmix)
#   cov       within term on the covariance scale, HWE variances 2p(1-p)
#   full_hwe  cov + between term, HWE variances      (what panels can support)
#   full_emp  cov + between term, sample variances    (should match exactly)
#
# Usage:
#   Rscript check_ld_mix_pooled.R <33kg_index.gz> <33kg_geno.gz> <33kg_pop_desc.txt> \
#     <panel_file.hdf5> <out_dir> [pairs=EUR:AFR,EUR:ASN] [n_blocks=5] [seed=1]
# <panel_file.hdf5> supplies the block ranges and SNPs (e.g. a fixed250kb
# genome panel's ldblk_1kg_chr22.hdf5); its chromosome is read from the file.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 5) {
  stop("Usage: Rscript check_ld_mix_pooled.R <index> <geno> <pop_desc> <panel_file.hdf5> <out_dir> [pairs] [n_blocks] [seed]")
}
index_file <- args[[1]]; geno_file <- args[[2]]; pop_desc_file <- args[[3]]
panel_file <- args[[4]]; out_dir <- args[[5]]
pairs <- strsplit(strsplit(if (length(args) >= 6) args[[6]] else "EUR:AFR,EUR:ASN", ",")[[1]], ":")
n_blocks <- if (length(args) >= 7) as.integer(args[[7]]) else 5L
seed <- if (length(args) >= 8) as.integer(args[[8]]) else 1L

suppressPackageStartupMessages(library(gauss))
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# Blocks: the first n_blocks blocks of the panel with at least 20 SNPs.
h5 <- hdf5r::H5File$new(panel_file, mode = "r")
chr <- h5$attr_open("chr")$read()
blk_names <- grep("^blk_", names(h5), value = TRUE)
blk_names <- blk_names[order(as.integer(sub("blk_", "", blk_names)))]
blocks <- list()
for (b in blk_names) {
  bp <- h5[[b]][["bp"]]$read()
  if (length(bp) >= 20) {
    blocks[[b]] <- list(bp = bp, a1 = h5[[b]][["a1"]]$read(), a2 = h5[[b]][["a2"]]$read(),
      start = h5[[b]]$attr_open("start_bp")$read(), end = h5[[b]]$attr_open("end_bp")$read())
  }
  if (length(blocks) == n_blocks) break
}
h5$close_all()
cat(sprintf("chr%d: %d blocks from %s\n", chr, length(blocks), panel_file))

read_geno <- function(label, blk) {
  g <- readSuperPopGenotypes(chr, blk$start, blk$end, label, index_file, geno_file, pop_desc_file,
    keep_bp = unique(as.integer(blk$bp)))
  pos <- match(paste(blk$bp, blk$a1, blk$a2), paste(g$snplist$bp, g$snplist$a1, g$snplist$a2))
  if (anyNA(pos)) stop(sprintf("%s: %d panel SNPs not in the reference.", label, sum(is.na(pos))))
  G <- g$genotypes[, pos, drop = FALSE]
  storage.mode(G) <- "double"
  G
}

moments <- function(G) {
  mu <- colMeans(G)
  list(R = stats::cor(G), af = mu / 2, var = colMeans(sweep(G, 2, mu)^2))
}

offdiag_err <- function(M, truth) {
  d <- (M - truth)[upper.tri(truth)]
  c(max_abs = max(abs(d)), rms = sqrt(mean(d^2)))
}

rows <- list()
set.seed(seed)
for (pr in pairs) {
  for (bn in names(blocks)) {
    blk <- blocks[[bn]]
    G1 <- read_geno(pr[1], blk); G2 <- read_geno(pr[2], blk)
    n <- min(nrow(G1), nrow(G2))
    G1 <- G1[sample(nrow(G1), n), , drop = FALSE]
    G2 <- G2[sample(nrow(G2), n), , drop = FALSE]
    # Keep SNPs with no missing calls and variation in both populations.
    keep <- colSums(is.na(G1)) == 0 & colSums(is.na(G2)) == 0 &
      apply(G1, 2, stats::var) > 0 & apply(G2, 2, stats::var) > 0
    G1 <- G1[, keep, drop = FALSE]; G2 <- G2[, keep, drop = FALSE]
    m1 <- moments(G1); m2 <- moments(G2)
    truth <- stats::cor(rbind(G1, G2))
    R <- list(m1$R, m2$R); af <- list(m1$af, m2$af); w <- c(0.5, 0.5)
    est <- list(
      linear = mix_ld_block(R, w = w, method = "linear"),
      cov = mix_ld_block(R, af, w, "cov"),
      full_hwe = mix_ld_block(R, af, w, "full"),
      full_emp = mix_ld_block(R, af, w, "full", geno_var_list = list(m1$var, m2$var))
    )
    for (nm in names(est)) {
      e <- offdiag_err(est[[nm]], truth)
      rows[[length(rows) + 1]] <- data.frame(pair = paste(pr, collapse = "+"), block = bn,
        n_per_pop = n, m_snps = sum(keep), m_dropped = length(keep) - sum(keep),
        max_abs_af_diff = max(abs(m1$af - m2$af)),
        method = nm, max_abs_err = e[["max_abs"]], rms_err = e[["rms"]])
    }
    cat(sprintf("%s %s: n=%d per pop, %d SNPs\n", paste(pr, collapse = "+"), bn, n, sum(keep)))
  }
}
res <- do.call(rbind, rows)
utils::write.table(res, file.path(out_dir, "ld_mix_pooled_check.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

cat("\nError vs pooled-genotype LD (off-diagonal), worst over blocks:\n")
summ <- stats::aggregate(cbind(max_abs_err, rms_err) ~ pair + method, res, max)
summ$method <- factor(summ$method, c("linear", "cov", "full_hwe", "full_emp"))
print(summ[order(summ$pair, summ$method), ], row.names = FALSE, digits = 3)

ok <- all(res$max_abs_err[res$method == "full_emp"] < 1e-8)
cat(sprintf("\nfull with sample variances matches pooled LD to 1e-8: %s\n", ok))
quit(status = if (ok) 0 else 1)
