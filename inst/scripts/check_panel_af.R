#!/usr/bin/env Rscript
# Checks the `af` dataset in PRS-CS panels against real 33KG data, on the
# first few blocks of one chromosome:
#   1. Builds aligned HapMap3 panels for every superpopulation (af written by
#      generate_prscs_ld_panels).
#   2. Strips af from a copy and re-adds it with add_prscs_panel_af; the two
#      must be identical.
#   3. Orientation: pools the superpopulation frequencies by sample size and
#      compares them with the index's af1ref column. If af counted a2 instead
#      of a1, the correlation would be strongly negative.
#
# Usage:
#   Rscript check_panel_af.R <33kg_index.gz> <33kg_geno.gz> <33kg_pop_desc.txt> \
#     <hm3_snpinfo> <out_dir> [chr=22] [n_blocks=5] [pops=EUR,ASN,AFR,AMR,SAS]
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 5) {
  stop("Usage: Rscript check_panel_af.R <index> <geno> <pop_desc> <hm3_snpinfo> <out_dir> [chr] [n_blocks] [pops]")
}
index_file <- args[[1]]; geno_file <- args[[2]]; pop_desc_file <- args[[3]]
hm3 <- args[[4]]; out_dir <- args[[5]]
chr <- if (length(args) >= 6) as.integer(args[[6]]) else 22L
n_blocks <- if (length(args) >= 7) as.integer(args[[7]]) else 5L
pops <- if (length(args) >= 8) strsplit(args[[8]], ",")[[1]] else c("EUR", "ASN", "AFR", "AMR", "SAS")

suppressPackageStartupMessages(library(gauss))
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

dirs <- generate_prscs_ld_panels(
  reference_index_file = index_file, reference_data_file = geno_file,
  reference_pop_desc_file = pop_desc_file, superpopulation_labels = pops,
  output_dir = out_dir, chromosomes = chr, block_size = 250000,
  maf_cutoff = 0.01, snp_filter = hm3, max_blocks_per_chr = n_blocks, verbose = FALSE
)

read_blocks <- function(panel_dir) {
  h5 <- hdf5r::H5File$new(file.path(panel_dir, sprintf("ldblk_1kg_chr%d.hdf5", chr)), mode = "r")
  on.exit(h5$close_all())
  blks <- grep("^blk_", names(h5), value = TRUE)
  blks <- blks[order(as.integer(sub("blk_", "", blks)))]
  do.call(rbind, lapply(blks, function(b) {
    g <- h5[[b]]
    if (length(g[["bp"]]$read()) == 0) return(NULL)
    data.frame(blk = b, bp = g[["bp"]]$read(), a1 = g[["a1"]]$read(), a2 = g[["a2"]]$read(),
      af = as.numeric(g[["af"]]$read()), stringsAsFactors = FALSE)
  }))
}

ok <- TRUE
written <- lapply(dirs, read_blocks)
cat(sprintf("chr%d, first %d blocks: %d shared SNPs per panel\n", chr, n_blocks, nrow(written[[1]])))

# 2. Re-add af to a stripped copy and compare.
for (pop in names(dirs)) {
  copy_dir <- file.path(out_dir, "readd", basename(dirs[[pop]]))
  dir.create(copy_dir, recursive = TRUE, showWarnings = FALSE)
  f <- file.path(copy_dir, sprintf("ldblk_1kg_chr%d.hdf5", chr))
  file.copy(file.path(dirs[[pop]], basename(f)), f, overwrite = TRUE)
  h5 <- hdf5r::H5File$new(f, mode = "r+")
  for (b in grep("^blk_", names(h5), value = TRUE)) h5[[b]]$link_delete("af")
  h5$attr_delete("af_allele")
  h5$close_all()
  add_prscs_panel_af(copy_dir, index_file, geno_file, pop_desc_file, chromosomes = chr, verbose = FALSE)
  readded <- read_blocks(copy_dir)
  same <- identical(readded$af, written[[pop]]$af)
  cat(sprintf("%s: re-added af identical to written af: %s (max |diff| %.3g)\n",
    pop, same, max(abs(readded$af - written[[pop]]$af))))
  ok <- ok && same
}

# 3. Orientation against the index's af1ref.
pop_desc <- utils::read.table(pop_desc_file, header = TRUE, sep = "\t", quote = "",
  comment.char = "", stringsAsFactors = FALSE, check.names = FALSE)
# The 33KG file calls this column Number_of_Subject; accept either spelling.
n_col <- intersect(c("Number_of_Subject", "Number_of_Subjects"), names(pop_desc))[1]
if (is.na(n_col)) stop("pop_desc has no Number_of_Subject(s) column.")
n_by_super <- tapply(pop_desc[[n_col]], toupper(pop_desc$Super_Population), sum)
cat("Sample sizes by superpopulation:\n"); print(n_by_super)
w <- n_by_super[toupper(names(dirs))]; w <- w / sum(w)
pooled <- Reduce(`+`, Map(function(d, wk) wk * d$af, written, w))

idx <- gzfile(index_file, "rt")
ref <- utils::read.table(idx, header = FALSE, stringsAsFactors = FALSE)[, 1:6]
close(idx)
names(ref) <- c("rsid", "chr", "bp", "a1", "a2", "af1ref")
ref <- ref[ref$chr == chr, ]
d <- written[[1]]
af1ref <- ref$af1ref[match(paste(d$bp, d$a1, d$a2), paste(ref$bp, ref$a1, ref$a2))]
r <- stats::cor(pooled, af1ref)
cat(sprintf("Pooled af vs index af1ref: cor = %.4f, median |diff| = %.4f, max |diff| = %.4f\n",
  r, stats::median(abs(pooled - af1ref)), max(abs(pooled - af1ref))))
cat(sprintf("Same comparison with 1 - af (as if af counted a2): cor = %.4f\n", stats::cor(1 - pooled, af1ref)))
oriented <- r > 0.9
cat(sprintf("af counts a1: %s\n", oriented))
ok <- ok && oriented

cat(if (ok) "ALL CHECKS PASSED\n" else "CHECK FAILED\n")
quit(status = if (ok) 0 else 1)
