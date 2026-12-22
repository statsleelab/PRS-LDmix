# Test doubles for computeSuperPopLDWindow -----------------------------------
#
# The real engine needs a BGZF-compressed reference_data_file with true
# bgzf_seek() virtual offsets baked into reference_index_file's fpos column --
# a plain-gzip fixture can't satisfy that (see src/bgzf.c's bgzf_seek()). So
# these tests exercise the orchestration layer (write_prscs_ld_chr,
# finalize_prscs_snpinfo, generate_prscs_ld_panel) against a mocked
# computeSuperPopLDWindow that mimics the real engine's contract: a data frame
# of SNPs in [start_bp, end_bp], and the same two "insufficient SNPs" error
# messages the real engine throws. Real-data verification against the actual
# 33KG reference happens separately (see plan's RedHawk verification step).

.mock_snp_pool <- function() {
  data.frame(
    rsid = c("rs1", "rs2", "rs3", "rs4", "rs5", "rs6"),
    chr = rep(1L, 6),
    bp = c(10L, 20L, 150L, 160L, 170L, 500L),
    a1 = c("A", "C", "G", "T", "A", "C"),
    a2 = c("G", "T", "A", "C", "G", "T"),
    af1pop = c(0.1, 0.2, 0.3, 0.4, 0.1, 0.2),
    stringsAsFactors = FALSE
  )
}

.mock_compute_superpop_ld_window <- function(chr, start_bp, end_bp, superpopulation_label,
                                             reference_index_file, reference_data_file,
                                             reference_pop_desc_file, maf_cutoff = NULL,
                                             missing_cutoff = NULL, min_snps = 2L, ...) {
  if (identical(superpopulation_label, "ZZZ")) {
    stop("Invalid superpopulation label: no reference populations selected.")
  }
  pool <- .mock_snp_pool()
  sub <- pool[pool$chr == chr & pool$bp >= start_bp & pool$bp <= end_bp, , drop = FALSE]
  if (nrow(sub) == 0) {
    stop("No SNPs found in requested region for provided reference index.")
  }
  if (nrow(sub) < min_snps) {
    stop(sprintf("Fewer than %d SNPs remain after missingness/MAF filtering.", min_snps))
  }
  m <- nrow(sub)
  cormat <- matrix(0.3, m, m)
  diag(cormat) <- 1
  list(snplist = sub, cormat = cormat)
}

# Fixture helpers --------------------------------------------------------

.write_toy_index <- function(path, snp_pool = .mock_snp_pool()) {
  idx <- data.frame(
    rsid = snp_pool$rsid, chr = snp_pool$chr, bp = snp_pool$bp,
    a1 = snp_pool$a1, a2 = snp_pool$a2, af1ref = snp_pool$af1pop, fpos = 0
  )
  con <- gzfile(path, "wt")
  write.table(idx, file = con, row.names = FALSE, col.names = FALSE, quote = FALSE)
  close(con)
}

.write_dummy_file <- function(path, lines = "dummy") {
  writeLines(lines, path)
}

.write_toy_pop_desc <- function(path) {
  writeLines(c(
    "Population_Abbreviation\tNumber_of_Subjects\tSuper_Population",
    "P1\t10\tEUR",
    "P2\t10\tEUR"
  ), path)
}

# write_prscs_ld_chr ------------------------------------------------------

test_that("write_prscs_ld_chr writes blk_1..blk_N at HDF5 root with ldblk/snplist", {
  skip_if_not_installed("hdf5r")

  td <- tempfile("gausstest"); dir.create(td)
  idx_path <- file.path(td, "toy_index.gz")
  geno_path <- file.path(td, "toy_geno.gz")
  pop_desc_path <- file.path(td, "toy_pop_desc.txt")
  panel_dir <- file.path(td, "ldblk_1kg_eur33kg")
  dir.create(panel_dir)

  .write_toy_index(idx_path)
  .write_dummy_file(geno_path)
  .write_toy_pop_desc(pop_desc_path)

  testthat::local_mocked_bindings(
    computeSuperPopLDWindow = .mock_compute_superpop_ld_window
  )

  # bp range 10..500, block_size=100 -> 5 contiguous blocks:
  # [10,109]=2 SNPs, [110,209]=3 SNPs, [210,309]=0, [310,409]=0, [410,509]=1
  result <- write_prscs_ld_chr(
    chr = 1,
    superpopulation_label = "EUR",
    panel_dir = panel_dir,
    reference_index_file = idx_path,
    reference_data_file = geno_path,
    reference_pop_desc_file = pop_desc_path,
    block_size = 100,
    verbose = FALSE
  )

  out_path <- file.path(panel_dir, "ldblk_1kg_chr1.hdf5")
  expect_true(file.exists(out_path))

  h5 <- hdf5r::H5File$new(out_path, mode = "r")
  on.exit(h5$close_all(), add = TRUE)

  # Root must contain ONLY blk_1..blk_5, no wrapping "blocks" group.
  root_names <- names(h5)
  expect_setequal(root_names, sprintf("blk_%d", 1:5))

  expect_equal(h5$attr_open("n_blocks")$read(), 5L)
  expect_equal(h5$attr_open("chr")$read(), 1L)
  expect_equal(h5$attr_open("superpopulation_label")$read(), "EUR")

  # blk_1: 2 SNPs, real content
  b1 <- h5[["blk_1"]]
  expect_true(all(c("ldblk", "snplist") %in% names(b1)))
  ld1 <- b1[["ldblk"]]$read()
  expect_equal(dim(ld1), c(2L, 2L))
  expect_equal(diag(ld1), c(1, 1), tolerance = 1e-8)
  expect_equal(ld1, t(ld1), tolerance = 1e-8)
  snplist1 <- b1[["snplist"]]$read()
  expect_setequal(snplist1, c("rs1", "rs2"))

  # blk_2: 3 SNPs, real content
  b2 <- h5[["blk_2"]]
  ld2 <- b2[["ldblk"]]$read()
  expect_equal(dim(ld2), c(3L, 3L))
  snplist2 <- b2[["snplist"]]$read()
  expect_setequal(snplist2, c("rs3", "rs4", "rs5"))

  # blk_3, blk_4: 0 SNPs -> empty stub blocks
  for (blk in c("blk_3", "blk_4")) {
    bg <- h5[[blk]]
    expect_equal(bg$attr_open("m_snps")$read(), 0L)
    expect_equal(dim(bg[["ldblk"]]$read()), c(0L, 0L))
    expect_length(bg[["snplist"]]$read(), 0)
  }

  # blk_5: 1 SNP -> "fewer than 2" stub block
  b5 <- h5[["blk_5"]]
  expect_equal(b5$attr_open("m_snps")$read(), 0L)
  expect_equal(dim(b5[["ldblk"]]$read()), c(0L, 0L))

  # Returned snpinfo covers exactly the 5 SNPs found in real (non-stub) blocks
  expect_equal(nrow(result), 5L)
  expect_setequal(result$rsid, c("rs1", "rs2", "rs3", "rs4", "rs5"))
  expect_true(all(c("chr", "rsid", "bp", "a1", "a2", "maf") %in% names(result)))

  # snpinfo sidecar was written
  sidecar <- file.path(panel_dir, ".snpinfo_part_chr1.tsv")
  expect_true(file.exists(sidecar))
})

test_that("write_prscs_ld_chr rethrows errors that are not 'insufficient SNPs'", {
  skip_if_not_installed("hdf5r")

  td <- tempfile("gausstest"); dir.create(td)
  idx_path <- file.path(td, "toy_index.gz")
  geno_path <- file.path(td, "toy_geno.gz")
  pop_desc_path <- file.path(td, "toy_pop_desc.txt")
  panel_dir <- file.path(td, "ldblk_1kg_zzz33kg")
  dir.create(panel_dir)

  .write_toy_index(idx_path)
  .write_dummy_file(geno_path)
  .write_toy_pop_desc(pop_desc_path)

  testthat::local_mocked_bindings(
    computeSuperPopLDWindow = .mock_compute_superpop_ld_window
  )

  expect_error(
    write_prscs_ld_chr(
      chr = 1,
      superpopulation_label = "ZZZ",
      panel_dir = panel_dir,
      reference_index_file = idx_path,
      reference_data_file = geno_path,
      reference_pop_desc_file = pop_desc_path,
      block_size = 100,
      verbose = FALSE
    ),
    "Invalid superpopulation label"
  )
})

# .build_contiguous_blocks -------------------------------------------------

test_that("contiguous blocks are non-overlapping and every SNP falls in exactly one", {
  bp <- c(10L, 20L, 150L, 160L, 170L, 500L)
  blocks <- .build_contiguous_blocks(bp, block_size = 100)

  # Contiguous, non-overlapping by construction: end_bp[i] + 1 == start_bp[i+1]
  expect_equal(blocks$start_bp[-1], blocks$end_bp[-nrow(blocks)] + 1L)

  membership <- vapply(bp, function(x) {
    sum(x >= blocks$start_bp & x <= blocks$end_bp)
  }, integer(1))
  expect_true(all(membership == 1L))
})

# finalize_prscs_snpinfo ----------------------------------------------------

test_that("finalize_prscs_snpinfo combines an in-memory snpinfo_list", {
  td <- tempfile("gausstest"); dir.create(td)

  part1 <- data.frame(chr = 1L, rsid = "rs1", bp = 10L, a1 = "A", a2 = "G", maf = 0.1, stringsAsFactors = FALSE)
  part2 <- data.frame(chr = 2L, rsid = "rs2", bp = 20L, a1 = "C", a2 = "T", maf = 0.2, stringsAsFactors = FALSE)

  out_path <- finalize_prscs_snpinfo(
    panel_dir = td,
    chromosomes = c(1, 2),
    snpinfo_list = list(part1, part2),
    verbose = FALSE
  )

  expect_equal(out_path, file.path(td, "snpinfo_1kg_hm3"))
  expect_true(file.exists(out_path))

  written <- read.table(out_path, header = TRUE, stringsAsFactors = FALSE)
  expect_equal(names(written), c("CHR", "SNP", "BP", "A1", "A2", "MAF"))
  expect_equal(written$SNP, c("rs1", "rs2"))
})

test_that("finalize_prscs_snpinfo reads and cleans up on-disk sidecars", {
  td <- tempfile("gausstest"); dir.create(td)

  part1 <- data.frame(chr = 1L, rsid = "rs1", bp = 10L, a1 = "A", a2 = "G", maf = 0.1, stringsAsFactors = FALSE)
  write.table(part1, file = file.path(td, ".snpinfo_part_chr1.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)

  out_path <- finalize_prscs_snpinfo(
    panel_dir = td,
    chromosomes = 1,
    cleanup_sidecars = TRUE,
    verbose = FALSE
  )

  expect_true(file.exists(out_path))
  expect_false(file.exists(file.path(td, ".snpinfo_part_chr1.tsv")))

  written <- read.table(out_path, header = TRUE, stringsAsFactors = FALSE)
  expect_equal(written$SNP, "rs1")
})

test_that("finalize_prscs_snpinfo errors clearly on missing sidecar files", {
  td <- tempfile("gausstest"); dir.create(td)
  expect_error(
    finalize_prscs_snpinfo(panel_dir = td, chromosomes = 1, verbose = FALSE),
    "Missing snpinfo sidecar"
  )
})

# generate_prscs_ld_panel ----------------------------------------------------

test_that("generate_prscs_ld_panel builds a '1kg'-named directory with panel + snpinfo", {
  skip_if_not_installed("hdf5r")

  td <- tempfile("gausstest"); dir.create(td)
  idx_path <- file.path(td, "toy_index.gz")
  geno_path <- file.path(td, "toy_geno.gz")
  pop_desc_path <- file.path(td, "toy_pop_desc.txt")
  output_dir <- file.path(td, "prscs_ref")
  dir.create(output_dir)

  .write_toy_index(idx_path)
  .write_dummy_file(geno_path)
  .write_toy_pop_desc(pop_desc_path)

  testthat::local_mocked_bindings(
    computeSuperPopLDWindow = .mock_compute_superpop_ld_window
  )

  panel_dir <- generate_prscs_ld_panel(
    reference_index_file = idx_path,
    reference_data_file = geno_path,
    reference_pop_desc_file = pop_desc_path,
    superpopulation_label = "EUR",
    output_dir = output_dir,
    chromosomes = 1,
    block_size = 100,
    verbose = FALSE
  )

  expect_true(grepl("1kg", basename(panel_dir)))
  expect_equal(basename(panel_dir), "ldblk_1kg_eur33kg")
  expect_true(file.exists(file.path(panel_dir, "ldblk_1kg_chr1.hdf5")))
  expect_true(file.exists(file.path(panel_dir, "snpinfo_1kg_hm3")))

  snpinfo <- read.table(file.path(panel_dir, "snpinfo_1kg_hm3"), header = TRUE, stringsAsFactors = FALSE)
  expect_equal(names(snpinfo), c("CHR", "SNP", "BP", "A1", "A2", "MAF"))
  expect_setequal(snpinfo$SNP, c("rs1", "rs2", "rs3", "rs4", "rs5"))

  # No leftover sidecar files after finalize
  expect_length(Sys.glob(file.path(panel_dir, ".snpinfo_part_chr*.tsv")), 0)
})

test_that("dry_run returns block boundaries and raw SNP counts without touching genotypes", {
  td <- tempfile("gausstest"); dir.create(td)
  idx_path <- file.path(td, "toy_index.gz")
  .write_toy_index(idx_path)

  plan <- generate_prscs_ld_panel(
    reference_index_file = idx_path,
    reference_data_file = "does_not_exist.gz",
    reference_pop_desc_file = "does_not_exist.txt",
    superpopulation_label = "EUR",
    output_dir = file.path(td, "prscs_ref"),
    chromosomes = 1,
    block_size = 100,
    dry_run = TRUE,
    verbose = FALSE
  )

  expect_s3_class(plan, "data.frame")
  expect_true(all(c("chr", "block", "start_bp", "end_bp", "n_snps_raw") %in% names(plan)))
  expect_equal(nrow(plan), 5L)
  expect_equal(plan$n_snps_raw, c(2L, 3L, 0L, 0L, 1L))
  # dry_run must not create the output directory
  expect_false(dir.exists(file.path(td, "prscs_ref")))
})

# generate_prscs_ld_panels (multi-population reconciliation) -----------------

# Simulates the real bug: the same nominal maf_cutoff retains a different SNP
# set per population because MAF is computed from that population's own
# allele frequency. EUR here drops rs4 (population-specific MAF), AFR drops
# rs1 -- so an unreconciled build would leave EUR with {rs1,rs2,rs3} and AFR
# with {rs2,rs3,rs4} in the same block, misaligning block-index-based mixing.
.mock_compute_superpop_ld_window_by_pop <- function(chr, start_bp, end_bp, superpopulation_label,
                                                     reference_index_file, reference_data_file,
                                                     reference_pop_desc_file, maf_cutoff = NULL,
                                                     missing_cutoff = NULL, min_snps = 2L, ...) {
  pool <- data.frame(
    rsid = c("rs1", "rs2", "rs3", "rs4", "rs5"),
    chr = rep(1L, 5),
    bp = c(10L, 20L, 30L, 40L, 500L),
    a1 = c("A", "C", "G", "T", "A"),
    a2 = c("G", "T", "A", "C", "G"),
    af1pop = c(0.05, 0.2, 0.3, 0.05, 0.2),
    stringsAsFactors = FALSE
  )
  sub <- pool[pool$chr == chr & pool$bp >= start_bp & pool$bp <= end_bp, , drop = FALSE]

  if (identical(superpopulation_label, "EUR")) {
    sub <- sub[sub$rsid != "rs4", , drop = FALSE]
  } else if (identical(superpopulation_label, "AFR")) {
    sub <- sub[sub$rsid != "rs1", , drop = FALSE]
  }

  if (nrow(sub) == 0) {
    stop("No SNPs found in requested region for provided reference index.")
  }
  if (nrow(sub) < min_snps) {
    stop(sprintf("Fewer than %d SNPs remain after missingness/MAF filtering.", min_snps))
  }
  m <- nrow(sub)
  cormat <- matrix(0.3, m, m)
  diag(cormat) <- 1
  list(snplist = sub, cormat = cormat)
}

test_that("generate_prscs_ld_panels reconciles per-population MAF-driven SNP mismatches", {
  skip_if_not_installed("hdf5r")

  td <- tempfile("gausstest"); dir.create(td)
  idx_path <- file.path(td, "toy_index.gz")
  geno_path <- file.path(td, "toy_geno.gz")
  pop_desc_path <- file.path(td, "toy_pop_desc.txt")
  output_dir <- file.path(td, "prscs_ref")
  dir.create(output_dir)

  snp_pool <- data.frame(
    rsid = c("rs1", "rs2", "rs3", "rs4", "rs5"),
    chr = rep(1L, 5),
    bp = c(10L, 20L, 30L, 40L, 500L),
    a1 = c("A", "C", "G", "T", "A"),
    a2 = c("G", "T", "A", "C", "G"),
    af1pop = c(0.05, 0.2, 0.3, 0.05, 0.2),
    stringsAsFactors = FALSE
  )
  .write_toy_index(idx_path, snp_pool = snp_pool)
  .write_dummy_file(geno_path)
  .write_toy_pop_desc(pop_desc_path)

  testthat::local_mocked_bindings(
    computeSuperPopLDWindow = .mock_compute_superpop_ld_window_by_pop
  )

  # bp range 10..500, block_size=100 -> blk_1=[10,109] holds rs1..rs4,
  # blk_5=[410,509] holds rs5 alone; blk_2..blk_4 are empty for everyone.
  panel_dirs <- generate_prscs_ld_panels(
    reference_index_file = idx_path,
    reference_data_file = geno_path,
    reference_pop_desc_file = pop_desc_path,
    superpopulation_labels = c("EUR", "AFR"),
    output_dir = output_dir,
    chromosomes = 1,
    block_size = 100,
    verbose = FALSE
  )

  expect_setequal(names(panel_dirs), c("EUR", "AFR"))
  expect_equal(basename(panel_dirs$EUR), "ldblk_1kg_eur33kg")
  expect_equal(basename(panel_dirs$AFR), "ldblk_1kg_afr33kg")

  h5_eur <- hdf5r::H5File$new(file.path(panel_dirs$EUR, "ldblk_1kg_chr1.hdf5"), mode = "r")
  on.exit(h5_eur$close_all(), add = TRUE)
  h5_afr <- hdf5r::H5File$new(file.path(panel_dirs$AFR, "ldblk_1kg_chr1.hdf5"), mode = "r")
  on.exit(h5_afr$close_all(), add = TRUE)

  # Reconciled: only the intersection {rs2, rs3} survives in blk_1 for BOTH
  # populations, not EUR's unreconciled {rs1,rs2,rs3} or AFR's {rs2,rs3,rs4}.
  expect_equal(h5_eur[["blk_1"]][["snplist"]]$read(), c("rs2", "rs3"))
  expect_equal(h5_afr[["blk_1"]][["snplist"]]$read(), c("rs2", "rs3"))
  expect_equal(h5_eur[["blk_1"]]$attr_open("m_snps")$read(), 2L)
  expect_equal(h5_afr[["blk_1"]]$attr_open("m_snps")$read(), 2L)
  expect_equal(dim(h5_eur[["blk_1"]][["ldblk"]]$read()), c(2L, 2L))
  expect_equal(dim(h5_afr[["blk_1"]][["ldblk"]]$read()), c(2L, 2L))

  # blk_5 holds rs5 alone in every population -> kept as a 1x1 block in both,
  # so whether a SNP survives doesn't depend on where block boundaries fall.
  expect_equal(h5_eur[["blk_5"]]$attr_open("m_snps")$read(), 1L)
  expect_equal(h5_afr[["blk_5"]]$attr_open("m_snps")$read(), 1L)
  # Stored as a 1x1 matrix (PRS-CS indexes ldblk as 2-D); hdf5r drops dims on read.
  expect_equal(h5_eur[["blk_5"]][["ldblk"]]$dims, c(1L, 1L))
  expect_equal(as.vector(h5_eur[["blk_5"]][["ldblk"]]$read()), 1)
  expect_equal(h5_eur[["blk_4"]]$attr_open("m_snps")$read(), 0L)

  snpinfo_eur <- read.table(file.path(panel_dirs$EUR, "snpinfo_1kg_hm3"), header = TRUE, stringsAsFactors = FALSE)
  snpinfo_afr <- read.table(file.path(panel_dirs$AFR, "snpinfo_1kg_hm3"), header = TRUE, stringsAsFactors = FALSE)
  expect_setequal(snpinfo_eur$SNP, c("rs2", "rs3", "rs5"))
  expect_setequal(snpinfo_afr$SNP, c("rs2", "rs3", "rs5"))
})

test_that("generate_prscs_ld_panels disambiguates duplicate/placeholder rsids by (bp, a1, a2)", {
  skip_if_not_installed("hdf5r")

  # Two distinct physical SNPs both use the common un-annotated-variant
  # placeholder rsid "." at different bp -- a real-world pattern in
  # 1000-Genomes-style reference panels. AFR drops the bp=10 "." SNP (as if
  # by population-specific MAF filtering) but keeps the bp=20 one; EUR keeps
  # both. Reconciling on rsid alone would intersect "." to a single entry
  # and, via match()'s first-occurrence semantics, silently pair EUR's bp=10
  # SNP with AFR's bp=20 SNP in the same block position.
  .mock_dup_rsid <- function(chr, start_bp, end_bp, superpopulation_label,
                             reference_index_file, reference_data_file,
                             reference_pop_desc_file, maf_cutoff = NULL,
                             missing_cutoff = NULL, min_snps = 2L, ...) {
    pool <- data.frame(
      rsid = c(".", ".", "rs3"),
      chr = rep(1L, 3),
      bp = c(10L, 20L, 30L),
      a1 = c("A", "C", "G"),
      a2 = c("G", "T", "A"),
      af1pop = c(0.2, 0.2, 0.2),
      stringsAsFactors = FALSE
    )
    sub <- pool[pool$chr == chr & pool$bp >= start_bp & pool$bp <= end_bp, , drop = FALSE]
    if (identical(superpopulation_label, "AFR")) {
      sub <- sub[sub$bp != 10L, , drop = FALSE]
    }
    if (nrow(sub) < min_snps) {
      stop(sprintf("Fewer than %d SNPs remain after missingness/MAF filtering.", min_snps))
    }
    m <- nrow(sub)
    cormat <- matrix(0.3, m, m)
    diag(cormat) <- 1
    list(snplist = sub, cormat = cormat)
  }

  td <- tempfile("gausstest"); dir.create(td)
  idx_path <- file.path(td, "toy_index.gz")
  geno_path <- file.path(td, "toy_geno.gz")
  pop_desc_path <- file.path(td, "toy_pop_desc.txt")
  output_dir <- file.path(td, "prscs_ref")
  dir.create(output_dir)

  snp_pool <- data.frame(
    rsid = c(".", ".", "rs3"),
    chr = rep(1L, 3),
    bp = c(10L, 20L, 30L),
    a1 = c("A", "C", "G"),
    a2 = c("G", "T", "A"),
    af1pop = c(0.2, 0.2, 0.2),
    stringsAsFactors = FALSE
  )
  .write_toy_index(idx_path, snp_pool = snp_pool)
  .write_dummy_file(geno_path)
  .write_toy_pop_desc(pop_desc_path)

  testthat::local_mocked_bindings(
    computeSuperPopLDWindow = .mock_dup_rsid
  )

  panel_dirs <- generate_prscs_ld_panels(
    reference_index_file = idx_path,
    reference_data_file = geno_path,
    reference_pop_desc_file = pop_desc_path,
    superpopulation_labels = c("EUR", "AFR"),
    output_dir = output_dir,
    chromosomes = 1,
    block_size = 100,
    verbose = FALSE
  )

  h5_eur <- hdf5r::H5File$new(file.path(panel_dirs$EUR, "ldblk_1kg_chr1.hdf5"), mode = "r")
  on.exit(h5_eur$close_all(), add = TRUE)
  h5_afr <- hdf5r::H5File$new(file.path(panel_dirs$AFR, "ldblk_1kg_chr1.hdf5"), mode = "r")
  on.exit(h5_afr$close_all(), add = TRUE)

  # Reconciled on (bp, a1, a2): only the bp=20 "." SNP and rs3 are common to
  # both populations -- the bp=10 "." SNP (EUR-only) must NOT be paired with
  # AFR's bp=20 "." SNP just because they share the placeholder rsid.
  expect_equal(h5_eur[["blk_1"]][["bp"]]$read(), c(20L, 30L))
  expect_equal(h5_afr[["blk_1"]][["bp"]]$read(), c(20L, 30L))
  expect_equal(h5_eur[["blk_1"]]$attr_open("m_snps")$read(), 2L)
  expect_equal(h5_afr[["blk_1"]]$attr_open("m_snps")$read(), 2L)
})

test_that("generate_prscs_ld_panels validation requires at least 2 superpopulation labels", {
  td <- tempfile("gausstest"); dir.create(td)
  idx_path <- file.path(td, "toy_index.gz")
  geno_path <- file.path(td, "toy_geno.gz")
  pop_desc_path <- file.path(td, "toy_pop_desc.txt")
  .write_toy_index(idx_path)
  .write_dummy_file(geno_path)
  .write_toy_pop_desc(pop_desc_path)

  expect_error(
    generate_prscs_ld_panels(
      reference_index_file = idx_path,
      reference_data_file = geno_path,
      reference_pop_desc_file = pop_desc_path,
      superpopulation_labels = "EUR",
      output_dir = file.path(td, "prscs_ref"),
      verbose = FALSE
    ),
    "2 or more"
  )
})

test_that("generate_prscs_ld_panels validation reports a missing reference_data_file/reference_pop_desc_file", {
  td <- tempfile("gausstest"); dir.create(td)
  idx_path <- file.path(td, "toy_index.gz")
  .write_toy_index(idx_path)

  expect_error(
    generate_prscs_ld_panels(
      reference_index_file = idx_path,
      reference_data_file = "does_not_exist.gz",
      reference_pop_desc_file = "does_not_exist.txt",
      superpopulation_labels = c("EUR", "AFR"),
      output_dir = file.path(td, "prscs_ref"),
      verbose = FALSE
    ),
    "Reference genotype file does not exist"
  )

  pop_desc_path <- file.path(td, "toy_pop_desc.txt")
  .write_toy_pop_desc(pop_desc_path)
  geno_path <- file.path(td, "toy_geno.gz")
  .write_dummy_file(geno_path)

  expect_error(
    generate_prscs_ld_panels(
      reference_index_file = idx_path,
      reference_data_file = geno_path,
      reference_pop_desc_file = "does_not_exist.txt",
      superpopulation_labels = c("EUR", "AFR"),
      output_dir = file.path(td, "prscs_ref"),
      verbose = FALSE
    ),
    "Reference population description file does not exist"
  )
})

# Argument validation --------------------------------------------------------

test_that("generate_prscs_ld_panel validation reports a missing reference_index_file", {
  expect_error(
    generate_prscs_ld_panel(
      reference_index_file = "missing.gz",
      reference_data_file = "missing2.gz",
      reference_pop_desc_file = "missing3.txt",
      superpopulation_label = "EUR",
      output_dir = tempdir()
    ),
    "Reference index file does not exist"
  )
})

test_that("write_prscs_ld_chr validation requires panel_dir to already exist", {
  td <- tempfile("gausstest"); dir.create(td)
  idx_path <- file.path(td, "toy_index.gz")
  geno_path <- file.path(td, "toy_geno.gz")
  pop_desc_path <- file.path(td, "toy_pop_desc.txt")
  .write_toy_index(idx_path)
  .write_dummy_file(geno_path)
  .write_toy_pop_desc(pop_desc_path)

  expect_error(
    write_prscs_ld_chr(
      chr = 1,
      superpopulation_label = "EUR",
      panel_dir = file.path(td, "does_not_exist"),
      reference_index_file = idx_path,
      reference_data_file = geno_path,
      reference_pop_desc_file = pop_desc_path,
      verbose = FALSE
    ),
    "'panel_dir' does not exist"
  )
})

# Custom blocks and SNP filter ---------------------------------------------

.write_toy_prscs_ref <- function(dir) {
  dir.create(dir)
  writeLines(c("CHR\tSNP\tBP\tA1\tA2\tMAF",
               "1\trsA\t100\tA\tG\t0.2", "1\trsB\t200\tC\tT\t0.2",
               "1\trsC\t400\tG\tA\t0.2", "1\trsD\t600\tT\tC\t0.2"),
             file.path(dir, "snpinfo_1kg_hm3"))
  h5 <- hdf5r::H5File$new(file.path(dir, "ldblk_1kg_chr1.hdf5"), mode = "w")
  on.exit(h5$close_all())
  g1 <- h5$create_group("blk_1")
  g1[["snplist"]] <- c("rsA", "rsB")
  g2 <- h5$create_group("blk_2")
  g2[["snplist"]] <- c("rsC", "rsD")
}

test_that("read_prscs_block_boundaries tiles the chromosome at midpoints between published blocks", {
  skip_if_not_installed("hdf5r")
  ref <- file.path(tempfile("prscsref"), "ldblk_1kg_eur")
  dir.create(dirname(ref))
  .write_toy_prscs_ref(ref)

  b <- read_prscs_block_boundaries(ref, chromosomes = 1)
  # Block 1 spans SNPs at 100-200, block 2 at 400-600: the cut is at 300.
  expect_equal(b$start_bp, c(1L, 301L))
  expect_equal(b$end_bp, c(300L, .Machine$integer.max))
  expect_equal(b$block, 1:2)
})

.mock_ld_window_keep_bp <- function(chr, start_bp, end_bp, superpopulation_label,
                                    reference_index_file, reference_data_file,
                                    reference_pop_desc_file, maf_cutoff = NULL,
                                    missing_cutoff = NULL, keep_bp = NULL, min_snps = 2L, ...) {
  pool <- .mock_snp_pool()
  sub <- pool[pool$chr == chr & pool$bp >= start_bp & pool$bp <= end_bp, , drop = FALSE]
  if (!is.null(keep_bp)) sub <- sub[sub$bp %in% keep_bp, , drop = FALSE]
  if (nrow(sub) == 0) stop("No SNPs found in requested region for provided reference index.")
  if (nrow(sub) < min_snps) stop(sprintf("Fewer than %d SNPs remain after missingness/MAF filtering.", min_snps))
  m <- nrow(sub)
  cormat <- matrix(0.3, m, m)
  diag(cormat) <- 1
  list(snplist = sub, cormat = cormat)
}

test_that("generate_prscs_ld_panels uses supplied blocks and keeps only filter SNPs", {
  skip_if_not_installed("hdf5r")
  td <- tempfile("gausstest"); dir.create(td)
  idx_path <- file.path(td, "toy_index.gz")
  geno_path <- file.path(td, "toy_geno.gz")
  pop_desc_path <- file.path(td, "toy_pop_desc.txt")
  .write_toy_index(idx_path)
  .write_dummy_file(geno_path)
  .write_toy_pop_desc(pop_desc_path)
  testthat::local_mocked_bindings(computeSuperPopLDWindow = .mock_ld_window_keep_bp)

  # Pool bp: 10, 20, 150, 160, 170, 500. Two custom blocks instead of tiles.
  blocks <- data.frame(chr = 1, start_bp = c(1, 100), end_bp = c(99, 1000))
  # rs3 is listed with alleles swapped (A/G vs reference G/A) and must still
  # match; rs4 at the right bp but with the wrong alleles must not.
  snp_filter <- data.frame(CHR = 1, BP = c(10, 20, 150, 160, 170),
                           A1 = c("A", "C", "A", "G", "A"), A2 = c("G", "T", "G", "A", "G"))

  dirs <- generate_prscs_ld_panels(
    reference_index_file = idx_path, reference_data_file = geno_path,
    reference_pop_desc_file = pop_desc_path, superpopulation_labels = c("EUR", "AFR"),
    output_dir = file.path(td, "out"), chromosomes = 1,
    blocks = blocks, snp_filter = snp_filter, verbose = FALSE
  )

  h5 <- hdf5r::H5File$new(file.path(dirs$EUR, "ldblk_1kg_chr1.hdf5"), mode = "r")
  on.exit(h5$close_all(), add = TRUE)
  expect_equal(h5$attr_open("n_blocks")$read(), 2L)
  expect_equal(h5$attr_open("block_partition")$read(), "custom")
  expect_false(h5$attr_exists("block_bp"))
  expect_equal(h5[["blk_1"]][["snplist"]]$read(), c("rs1", "rs2"))
  expect_equal(h5[["blk_2"]][["snplist"]]$read(), c("rs3", "rs5"))
  expect_equal(h5[["blk_2"]]$attr_open("start_bp")$read(), 100L)
})

test_that("generate_prscs_ld_panels rejects invalid blocks and SNP filters", {
  td <- tempfile("gausstest"); dir.create(td)
  idx_path <- file.path(td, "toy_index.gz")
  geno_path <- file.path(td, "toy_geno.gz")
  pop_desc_path <- file.path(td, "toy_pop_desc.txt")
  .write_toy_index(idx_path)
  .write_dummy_file(geno_path)
  .write_toy_pop_desc(pop_desc_path)
  run <- function(...) generate_prscs_ld_panels(
    reference_index_file = idx_path, reference_data_file = geno_path,
    reference_pop_desc_file = pop_desc_path, superpopulation_labels = c("EUR", "AFR"),
    output_dir = file.path(td, "out"), chromosomes = 1, verbose = FALSE, ...)

  expect_error(run(blocks = data.frame(chr = 1, start_bp = c(1, 50), end_bp = c(60, 100))),
               "overlap")
  expect_error(run(blocks = data.frame(chr = 2, start_bp = 1, end_bp = 100)),
               "no rows for chromosome")
  expect_error(run(blocks = data.frame(chr = 1, start = 1, end = 100)),
               "columns chr, start_bp, end_bp")
  expect_error(run(blocks = data.frame(chr = 1, start_bp = c(1, 200), end_bp = c(100, 1000))),
               "gap")
  expect_error(run(snp_filter = data.frame(chr = 1, bp = 10)),
               "columns chr, bp, a1, a2")
  expect_error(run(snp_filter = file.path(td, "no_such_file")), "does not exist")
})

test_that("fixed tiles and custom blocks retain the same SNPs", {
  skip_if_not_installed("hdf5r")
  td <- tempfile("gausstest"); dir.create(td)
  idx_path <- file.path(td, "toy_index.gz")
  geno_path <- file.path(td, "toy_geno.gz")
  pop_desc_path <- file.path(td, "toy_pop_desc.txt")
  .write_toy_index(idx_path)
  .write_dummy_file(geno_path)
  .write_toy_pop_desc(pop_desc_path)
  testthat::local_mocked_bindings(computeSuperPopLDWindow = .mock_ld_window_keep_bp)
  # Filter file in PRS-CS snpinfo layout; rs6 (bp 500) sits alone in its tile.
  filter_path <- file.path(td, "snpinfo_1kg_hm3")
  write.table(data.frame(CHR = 1, SNP = c("rs1", "rs3", "rs6"), BP = c(10, 150, 500),
                         A1 = c("A", "G", "C"), A2 = c("G", "A", "T"), MAF = 0.2),
              filter_path, sep = "\t", quote = FALSE, row.names = FALSE)
  build <- function(out, ...) generate_prscs_ld_panels(
    reference_index_file = idx_path, reference_data_file = geno_path,
    reference_pop_desc_file = pop_desc_path, superpopulation_labels = c("EUR", "AFR"),
    output_dir = file.path(td, out), chromosomes = 1, verbose = FALSE,
    snp_filter = filter_path, ...)

  fixed <- build("fixed", block_size = 100)
  custom <- build("custom", blocks = data.frame(chr = 1, start_bp = 1, end_bp = 1000))
  read_info <- function(d) read.table(file.path(d, "snpinfo_1kg_hm3"), header = TRUE, stringsAsFactors = FALSE)
  # Fixed tiles put each filter SNP in its own block; the custom block holds all
  # three. Both must keep the same SNPs, in the same order.
  expect_identical(read_info(fixed$EUR), read_info(custom$EUR))
  expect_equal(read_info(fixed$EUR)$SNP, c("rs1", "rs3", "rs6"))
})

test_that("generate_prscs_ld_panels passes sample_keep to the LD engine and records it", {
  skip_if_not_installed("hdf5r")

  td <- tempfile("gausstest"); dir.create(td)
  idx_path <- file.path(td, "toy_index.gz")
  geno_path <- file.path(td, "toy_geno.gz")
  pop_desc_path <- file.path(td, "toy_pop_desc.txt")
  output_dir <- file.path(td, "prscs_ref")
  dir.create(output_dir)
  .write_toy_index(idx_path)
  .write_dummy_file(geno_path)
  .write_toy_pop_desc(pop_desc_path)

  seen <- list()
  testthat::local_mocked_bindings(
    computeSuperPopLDWindow = function(..., sample_keep = NULL) {
      seen[[length(seen) + 1]] <<- sample_keep
      .mock_compute_superpop_ld_window(...)
    }
  )

  keep <- list(P2 = c(4, 1, 2), P1 = c(3, 5))
  panel_dirs <- generate_prscs_ld_panels(
    reference_index_file = idx_path,
    reference_data_file = geno_path,
    reference_pop_desc_file = pop_desc_path,
    superpopulation_labels = c("EUR", "AFR"),
    output_dir = output_dir,
    chromosomes = 1,
    block_size = 100,
    verbose = FALSE,
    sample_keep = keep
  )

  expect_gt(length(seen), 0)
  for (s in seen) expect_identical(s, list(P2 = c(1L, 2L, 4L), P1 = c(3L, 5L)))

  h5 <- hdf5r::H5File$new(file.path(panel_dirs$EUR, "ldblk_1kg_chr1.hdf5"), mode = "r")
  on.exit(h5$close_all(), add = TRUE)
  expect_true(h5$attr_open("sample_keep")$read())
  expect_true(nzchar(h5$attr_open("sample_keep_md5")$read()))

  expect_error(
    generate_prscs_ld_panels(
      reference_index_file = idx_path, reference_data_file = geno_path,
      reference_pop_desc_file = pop_desc_path, superpopulation_labels = c("EUR", "AFR"),
      output_dir = output_dir, chromosomes = 1, block_size = 100, verbose = FALSE,
      sample_keep = list(1:3)
    ),
    "named by population"
  )
})

# Allele frequencies in panels ---------------------------------------------

# Like .mock_compute_superpop_ld_window_by_pop, but each population has its
# own a1 frequencies so a mix-up between panels would show.
.af_by_pop <- list(
  EUR = c(rs1 = 0.05, rs2 = 0.20, rs3 = 0.30, rs4 = 0.05, rs5 = 0.20),
  AFR = c(rs1 = 0.40, rs2 = 0.60, rs3 = 0.15, rs4 = 0.35, rs5 = 0.70)
)

.mock_ld_window_af_by_pop <- function(chr, start_bp, end_bp, superpopulation_label, ...,
                                      min_snps = 2L) {
  out <- .mock_compute_superpop_ld_window_by_pop(
    chr, start_bp, end_bp, superpopulation_label, ..., min_snps = min_snps
  )
  out$snplist$af1pop <- unname(.af_by_pop[[superpopulation_label]][out$snplist$rsid])
  out
}

# Genotypes (10 individuals) whose a1 frequency is exactly .af_by_pop, except
# rs2: one missing call and 12 a1 copies in the other 9 individuals, so its
# frequency is 12/18 only if the denominator counts non-missing genotypes.
.mock_read_superpop_genotypes <- function(chr, start_bp, end_bp, superpopulation_label,
                                          reference_index_file, reference_data_file,
                                          reference_pop_desc_file, keep_bp = NULL,
                                          sample_keep = NULL) {
  pool <- .mock_snp_pool()[1:5, ]
  pool$bp <- c(10L, 20L, 30L, 40L, 500L)
  sub <- pool[pool$bp >= start_bp & pool$bp <= end_bp, , drop = FALSE]
  if (!is.null(keep_bp)) sub <- sub[sub$bp %in% keep_bp, , drop = FALSE]
  af <- .af_by_pop[[superpopulation_label]][sub$rsid]
  geno <- vapply(af, function(p) {
    k <- round(p * 20)
    g <- c(rep(2L, k %/% 2), rep(1L, k %% 2))
    c(g, rep(0L, 10 - length(g)))
  }, integer(10))
  geno <- matrix(geno, nrow = 10)
  if ("rs2" %in% sub$rsid) {
    j <- which(sub$rsid == "rs2")
    geno[, j] <- c(2L, 2L, 2L, 2L, 2L, 2L, 0L, 0L, 0L, NA_integer_)
  }
  list(snplist = sub[, c("rsid", "chr", "bp", "a1", "a2")], genotypes = geno,
    samples = data.frame(population = rep("P1", 10), position = 1:10))
}

.build_af_test_panels <- function(td) {
  idx_path <- file.path(td, "toy_index.gz")
  geno_path <- file.path(td, "toy_geno.gz")
  pop_desc_path <- file.path(td, "toy_pop_desc.txt")
  output_dir <- file.path(td, "prscs_ref")
  dir.create(output_dir)
  snp_pool <- .mock_snp_pool()[1:5, ]
  snp_pool$bp <- c(10L, 20L, 30L, 40L, 500L)
  .write_toy_index(idx_path, snp_pool = snp_pool)
  .write_dummy_file(geno_path)
  .write_toy_pop_desc(pop_desc_path)
  dirs <- generate_prscs_ld_panels(
    reference_index_file = idx_path, reference_data_file = geno_path,
    reference_pop_desc_file = pop_desc_path, superpopulation_labels = c("EUR", "AFR"),
    output_dir = output_dir, chromosomes = 1, block_size = 100, verbose = FALSE
  )
  list(dirs = dirs, idx = idx_path, geno = geno_path, pop_desc = pop_desc_path)
}

.read_af <- function(panel_dir) {
  h5 <- hdf5r::H5File$new(file.path(panel_dir, "ldblk_1kg_chr1.hdf5"), mode = "r")
  on.exit(h5$close_all())
  blks <- sprintf("blk_%d", 1:5)
  list(
    allele = h5$attr_open("af_allele")$read(),
    af = lapply(stats::setNames(blks, blks), function(b) as.numeric(h5[[b]][["af"]]$read())),
    snplist = lapply(stats::setNames(blks, blks), function(b) h5[[b]][["snplist"]]$read())
  )
}

test_that("generate_prscs_ld_panels stores each population's own a1 frequency", {
  skip_if_not_installed("hdf5r")
  td <- tempfile("gausstest"); dir.create(td)
  testthat::local_mocked_bindings(computeSuperPopLDWindow = .mock_ld_window_af_by_pop)
  p <- .build_af_test_panels(td)

  eur <- .read_af(p$dirs$EUR)
  afr <- .read_af(p$dirs$AFR)
  expect_identical(eur$allele, "a1")
  # Same SNPs in both panels (reconciled to rs2, rs3), different frequencies.
  expect_identical(eur$snplist$blk_1, c("rs2", "rs3"))
  expect_identical(afr$snplist$blk_1, c("rs2", "rs3"))
  expect_equal(eur$af$blk_1, c(0.20, 0.30))
  expect_equal(afr$af$blk_1, c(0.60, 0.15))
  expect_equal(eur$af$blk_5, 0.20)
  expect_equal(afr$af$blk_5, 0.70)
  # Empty stub blocks get an empty af, same length as snplist.
  for (b in c("blk_2", "blk_3", "blk_4")) expect_length(eur$af[[b]], 0)
})

test_that("write_prscs_ld_chr stores af in snplist order", {
  skip_if_not_installed("hdf5r")
  td <- tempfile("gausstest"); dir.create(td)
  idx_path <- file.path(td, "toy_index.gz")
  panel_dir <- file.path(td, "ldblk_1kg_eur33kg"); dir.create(panel_dir)
  .write_toy_index(idx_path)
  .write_dummy_file(file.path(td, "g.gz"))
  .write_toy_pop_desc(file.path(td, "pd.txt"))
  testthat::local_mocked_bindings(computeSuperPopLDWindow = .mock_compute_superpop_ld_window)
  write_prscs_ld_chr(1, "EUR", panel_dir, idx_path, file.path(td, "g.gz"),
    file.path(td, "pd.txt"), block_size = 100, verbose = FALSE)

  h5 <- hdf5r::H5File$new(file.path(panel_dir, "ldblk_1kg_chr1.hdf5"), mode = "r")
  on.exit(h5$close_all(), add = TRUE)
  expect_identical(h5$attr_open("af_allele")$read(), "a1")
  pool <- .mock_snp_pool()
  snps <- h5[["blk_2"]][["snplist"]]$read()
  expect_equal(as.numeric(h5[["blk_2"]][["af"]]$read()), pool$af1pop[match(snps, pool$rsid)])
  expect_length(h5[["blk_3"]][["af"]]$read(), 0)
})

test_that("add_prscs_panel_af adds af to a panel built without it", {
  skip_if_not_installed("hdf5r")
  td <- tempfile("gausstest"); dir.create(td)
  testthat::local_mocked_bindings(
    computeSuperPopLDWindow = .mock_ld_window_af_by_pop,
    readSuperPopGenotypes = .mock_read_superpop_genotypes
  )
  p <- .build_af_test_panels(td)
  written <- .read_af(p$dirs$AFR)

  # Strip af, as in a panel from before af was stored.
  h5 <- hdf5r::H5File$new(file.path(p$dirs$AFR, "ldblk_1kg_chr1.hdf5"), mode = "r+")
  for (b in sprintf("blk_%d", 1:5)) h5[[b]]$link_delete("af")
  h5$attr_delete("af_allele")
  h5$close_all()

  res <- add_prscs_panel_af(p$dirs$AFR, p$idx, p$geno, p$pop_desc, chromosomes = 1, verbose = FALSE)
  expect_equal(res$n_snps, 3L)

  added <- .read_af(p$dirs$AFR)
  expect_identical(added$allele, "a1")
  # rs2's frequency comes from 9 non-missing individuals: 12 / 18.
  expect_equal(added$af$blk_1, c(12 / 18, 0.15))
  expect_equal(added$af$blk_5, written$af$blk_5)
  expect_length(added$af$blk_2, 0)
  # LD and SNP lists untouched.
  expect_identical(added$snplist, written$snplist)
})

test_that("add_prscs_panel_af refuses to overwrite unless asked", {
  skip_if_not_installed("hdf5r")
  td <- tempfile("gausstest"); dir.create(td)
  testthat::local_mocked_bindings(
    computeSuperPopLDWindow = .mock_ld_window_af_by_pop,
    readSuperPopGenotypes = .mock_read_superpop_genotypes
  )
  p <- .build_af_test_panels(td)
  expect_error(
    add_prscs_panel_af(p$dirs$EUR, p$idx, p$geno, p$pop_desc, chromosomes = 1, verbose = FALSE),
    "already has 'af'"
  )
  add_prscs_panel_af(p$dirs$EUR, p$idx, p$geno, p$pop_desc, chromosomes = 1,
    overwrite = TRUE, verbose = FALSE)
  expect_equal(.read_af(p$dirs$EUR)$af$blk_5, 0.20)
})

test_that("add_prscs_panel_af stops, without writing, when a SNP is not in the reference", {
  skip_if_not_installed("hdf5r")
  td <- tempfile("gausstest"); dir.create(td)
  testthat::local_mocked_bindings(
    computeSuperPopLDWindow = .mock_ld_window_af_by_pop,
    readSuperPopGenotypes = function(...) {
      g <- .mock_read_superpop_genotypes(...)
      g$snplist$a2[g$snplist$rsid == "rs3"] <- "T"   # allele mismatch
      g
    }
  )
  p <- .build_af_test_panels(td)
  before <- .read_af(p$dirs$EUR)
  expect_error(
    add_prscs_panel_af(p$dirs$EUR, p$idx, p$geno, p$pop_desc, chromosomes = 1,
      overwrite = TRUE, verbose = FALSE),
    "not found in the reference"
  )
  expect_identical(.read_af(p$dirs$EUR), before)
})

test_that("add_prscs_panel_af checks the panel's label and sample_keep", {
  skip_if_not_installed("hdf5r")
  td <- tempfile("gausstest"); dir.create(td)
  testthat::local_mocked_bindings(
    computeSuperPopLDWindow = .mock_ld_window_af_by_pop,
    readSuperPopGenotypes = .mock_read_superpop_genotypes
  )
  p <- .build_af_test_panels(td)
  expect_error(
    add_prscs_panel_af(p$dirs$EUR, p$idx, p$geno, p$pop_desc, chromosomes = 1,
      superpopulation_label = "AFR", overwrite = TRUE, verbose = FALSE),
    "was built for EUR"
  )
  expect_error(
    add_prscs_panel_af(p$dirs$EUR, p$idx, p$geno, p$pop_desc, chromosomes = 1,
      sample_keep = list(P1 = 1:3, P2 = 1:3), overwrite = TRUE, verbose = FALSE),
    "built from all samples"
  )
  expect_error(
    add_prscs_panel_af(p$dirs$EUR, p$idx, p$geno, p$pop_desc, chromosomes = 2, verbose = FALSE),
    "Missing panel file"
  )
})
