#!/usr/bin/env Rscript
# Adds the `af` dataset to one chromosome file of an existing PRS-CS panel,
# safely:
#   1. If a sha256 list is given, the current file must match its entry
#      there (e.g. the Zenodo bundle's FILES.sha256, so the bundle holds a
#      byte-exact copy of the original).
#   2. Works on a copy next to the original; the original is untouched until
#      the end.
#   3. Runs add_prscs_panel_af() on the copy, then checks that every block's
#      ldblk, snplist, bp, a1 and a2 are identical to the original and that
#      af has one value in [0, 1] per SNP.
#   4. Replaces the original with the copy (rename on the same filesystem)
#      and appends old/new sha256 to a TSV log.
#
# Usage:
#   Rscript add_af_to_panel_chr.R <panel_dir> <chr> <33kg_index.gz> <33kg_geno.gz> \
#     <33kg_pop_desc.txt> <log_tsv> [sha256_list] [sha256_key_prefix]
# sha256_key_prefix is the path prefix used for this panel in sha256_list,
# e.g. "ldblk_1kg_eur33kg_250kb".
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 6) {
  stop("Usage: Rscript add_af_to_panel_chr.R <panel_dir> <chr> <index> <geno> <pop_desc> <log_tsv> [sha256_list] [sha256_key_prefix]")
}
panel_dir <- args[[1]]; chr <- as.integer(args[[2]])
index_file <- args[[3]]; geno_file <- args[[4]]; pop_desc_file <- args[[5]]
log_tsv <- args[[6]]
sha_list <- if (length(args) >= 7) args[[7]] else NA
sha_prefix <- if (length(args) >= 8) args[[8]] else NA

suppressPackageStartupMessages(library(gauss))

fname <- sprintf("ldblk_1kg_chr%d.hdf5", chr)
orig <- file.path(panel_dir, fname)
if (!file.exists(orig)) stop("No such file: ", orig)

sha256 <- function(path) {
  out <- system2("sha256sum", shQuote(path), stdout = TRUE)
  strsplit(out, "[[:space:]]+")[[1]][1]
}

# Skip a file that already has af (rerun after a partial array).
h5 <- hdf5r::H5File$new(orig, mode = "r")
already <- h5$attr_exists("af_allele")
h5$close_all()
if (already) {
  message(orig, " already has af; nothing to do.")
  quit(status = 0)
}

old_sha <- sha256(orig)
if (!is.na(sha_list)) {
  key <- file.path(sha_prefix, fname)
  lines <- readLines(sha_list)
  hit <- lines[endsWith(lines, paste0("  ", key))]
  if (length(hit) != 1) stop("No unique entry for ", key, " in ", sha_list)
  expected <- strsplit(hit, "[[:space:]]+")[[1]][1]
  if (!identical(expected, old_sha)) {
    stop(sprintf("%s does not match %s (%s): the backup is not a copy of this file; not modifying it.",
      orig, sha_list, key))
  }
  message("Original matches ", key, " in ", basename(sha_list))
}

# Copy into a hidden work dir inside the panel dir (same filesystem, so the
# final rename is atomic).
work <- file.path(panel_dir, sprintf(".af_work_chr%d", chr))
unlink(work, recursive = TRUE)
dir.create(work)
on.exit(unlink(work, recursive = TRUE), add = TRUE)
copy <- file.path(work, fname)
stopifnot(file.copy(orig, copy))
if (!identical(sha256(copy), old_sha)) stop("Copy of ", orig, " does not match the original.")

t0 <- Sys.time()
res <- add_prscs_panel_af(work, index_file, geno_file, pop_desc_file, chromosomes = chr, verbose = FALSE)
message(sprintf("af added to %d blocks / %d SNPs in %s", res$n_blocks, res$n_snps, format(Sys.time() - t0)))

# Check the copy against the original.
a <- hdf5r::H5File$new(orig, mode = "r")
b <- hdf5r::H5File$new(copy, mode = "r")
blks <- grep("^blk_[0-9]+$", names(a), value = TRUE)
if (!setequal(blks, grep("^blk_[0-9]+$", names(b), value = TRUE))) stop("Block sets differ.")
for (blk in blks) {
  for (d in c("ldblk", "snplist", "bp", "a1", "a2")) {
    if (!identical(a[[blk]][[d]]$read(), b[[blk]][[d]]$read())) stop(sprintf("%s/%s changed.", blk, d))
  }
  af <- b[[blk]][["af"]]$read()
  m <- length(a[[blk]][["snplist"]]$read())
  if (length(af) != m || anyNA(af) || any(af < 0 | af > 1)) stop(sprintf("%s/af is malformed.", blk))
}
if (!identical(b$attr_open("af_allele")$read(), "a1")) stop("af_allele attribute missing.")
a$close_all(); b$close_all()
message("Copy checked: LD and SNP data identical in all ", length(blks), " blocks; af well formed.")

new_sha <- sha256(copy)
if (!file.rename(copy, orig)) stop("Could not move the checked copy over ", orig)

row <- data.frame(panel_dir = normalizePath(panel_dir), chr = chr, n_blocks = res$n_blocks,
  n_snps = res$n_snps, sha256_before = old_sha, sha256_after = new_sha,
  date = format(Sys.time(), "%Y-%m-%d %H:%M:%S"))
dir.create(dirname(log_tsv), recursive = TRUE, showWarnings = FALSE)
utils::write.table(row, log_tsv, sep = "\t", quote = FALSE, row.names = FALSE,
  append = file.exists(log_tsv), col.names = !file.exists(log_tsv))
message("Done: ", orig)
