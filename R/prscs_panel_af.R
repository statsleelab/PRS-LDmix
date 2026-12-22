#' Add allele frequencies to an existing PRS-CS LD panel
#'
#' Panels written before allele frequencies were stored have no \code{af}
#' dataset in their blocks. This function adds one to every block without
#' recomputing LD: for each block it reads the reference genotypes of the
#' SNPs already in the block and writes the frequency of \code{a1}, in
#' \code{snplist} order. The result is the same \code{af} that
#' \code{\link{generate_prscs_ld_panels}} now writes (the frequency is
#' computed the same way, over non-missing genotypes of the selected
#' individuals).
#'
#' Every SNP in a block must be found in the reference by
#' \code{(bp, a1, a2)}; otherwise the function stops before writing that
#' chromosome. Nothing else in the file changes. The file attribute
#' \code{af_allele} is set to \code{"a1"}.
#'
#' @param panel_dir Panel directory holding \code{ldblk_1kg_chr<chr>.hdf5}
#'   files.
#' @param reference_index_file Reference panel index file used to build the
#'   panel.
#' @param reference_data_file Reference panel genotype data file.
#' @param reference_pop_desc_file Reference panel population description file.
#' @param chromosomes Chromosomes to process. Defaults to 1:22.
#' @param superpopulation_label Superpopulation the panel was built for.
#'   Defaults to the file's \code{superpopulation_label} attribute; if given,
#'   it must match that attribute.
#' @param sample_keep The \code{sample_keep} list the panel was built with, if
#'   any. Required when the panel records \code{sample_keep = TRUE}, and
#'   checked against its \code{sample_keep_md5}.
#' @param overwrite If \code{FALSE} (default), stop when a chromosome file
#'   already has \code{af} datasets.
#' @param verbose Print progress messages.
#'
#' @return Invisibly, a data frame with one row per chromosome: \code{chr},
#'   \code{n_blocks}, \code{n_snps}.
#' @export
add_prscs_panel_af <- function(panel_dir,
                               reference_index_file,
                               reference_data_file,
                               reference_pop_desc_file,
                               chromosomes = 1:22,
                               superpopulation_label = NULL,
                               sample_keep = NULL,
                               overwrite = FALSE,
                               verbose = TRUE) {
  if (!is.character(panel_dir) || length(panel_dir) != 1 || !dir.exists(panel_dir)) {
    stop("'panel_dir' must be an existing directory.", call. = FALSE)
  }
  for (f in c(reference_index_file, reference_data_file, reference_pop_desc_file)) {
    if (!is.character(f) || length(f) != 1 || !file.exists(f)) {
      stop(sprintf("Reference file not found: %s", f), call. = FALSE)
    }
  }
  if (!is.numeric(chromosomes) || length(chromosomes) == 0 || anyNA(chromosomes)) {
    stop("'chromosomes' must be a non-empty integer vector.", call. = FALSE)
  }
  if (!requireNamespace("hdf5r", quietly = TRUE)) {
    stop("Package 'hdf5r' is required. Please install it with install.packages('hdf5r').", call. = FALSE)
  }
  if (!is.null(sample_keep)) sample_keep <- .normalize_sample_keep(sample_keep)

  h5_paths <- file.path(panel_dir, sprintf("ldblk_1kg_chr%d.hdf5", as.integer(chromosomes)))
  missing <- !file.exists(h5_paths)
  if (any(missing)) {
    stop(sprintf("Missing panel file(s) for chromosome(s): %s",
      paste(chromosomes[missing], collapse = ", ")), call. = FALSE)
  }

  summary <- vector("list", length(chromosomes))
  for (k in seq_along(chromosomes)) {
    summary[[k]] <- .add_af_to_chr_file(
      h5_path = h5_paths[k],
      chr = as.integer(chromosomes[k]),
      reference_index_file = reference_index_file,
      reference_data_file = reference_data_file,
      reference_pop_desc_file = reference_pop_desc_file,
      superpopulation_label = superpopulation_label,
      sample_keep = sample_keep,
      overwrite = overwrite,
      verbose = verbose
    )
  }
  invisible(do.call(rbind, summary))
}

.add_af_to_chr_file <- function(h5_path, chr, reference_index_file, reference_data_file,
                                reference_pop_desc_file, superpopulation_label,
                                sample_keep, overwrite, verbose) {
  h5 <- hdf5r::H5File$new(h5_path, mode = "r+")
  on.exit(h5$close_all(), add = TRUE)

  file_label <- if (h5$attr_exists("superpopulation_label")) h5$attr_open("superpopulation_label")$read() else NULL
  label <- if (is.null(superpopulation_label)) file_label else toupper(superpopulation_label)
  if (is.null(label)) {
    stop(sprintf("%s has no superpopulation_label attribute; pass 'superpopulation_label'.", h5_path), call. = FALSE)
  }
  if (!is.null(file_label) && !identical(label, file_label)) {
    stop(sprintf("'superpopulation_label' is %s but %s was built for %s.", label, h5_path, file_label), call. = FALSE)
  }

  built_with_keep <- h5$attr_exists("sample_keep") && isTRUE(h5$attr_open("sample_keep")$read())
  if (built_with_keep) {
    if (is.null(sample_keep)) {
      stop(sprintf("%s was built with sample_keep; pass the same 'sample_keep'.", h5_path), call. = FALSE)
    }
    if (!identical(.md5_of(.sample_keep_keys(sample_keep)), h5$attr_open("sample_keep_md5")$read())) {
      stop(sprintf("'sample_keep' does not match the one %s was built with (md5 differs).", h5_path), call. = FALSE)
    }
  } else if (!is.null(sample_keep)) {
    stop(sprintf("%s was built from all samples; 'sample_keep' must be NULL.", h5_path), call. = FALSE)
  }

  blk_names <- grep("^blk_[0-9]+$", names(h5), value = TRUE)
  blk_names <- blk_names[order(as.integer(sub("^blk_", "", blk_names)))]

  has_af <- vapply(blk_names, function(b) h5[[b]]$exists("af"), logical(1))
  if (any(has_af) && !overwrite) {
    stop(sprintf("%s already has 'af' in %d block(s); use overwrite = TRUE to replace.",
      h5_path, sum(has_af)), call. = FALSE)
  }

  # Compute every block first, then write, so a mismatch leaves the file unchanged.
  af_by_blk <- vector("list", length(blk_names))
  for (i in seq_along(blk_names)) {
    blk <- h5[[blk_names[i]]]
    for (d in c("bp", "a1", "a2")) {
      if (!blk$exists(d)) {
        stop(sprintf("%s/%s has no '%s' dataset; cannot match SNPs to the reference.",
          h5_path, blk_names[i], d), call. = FALSE)
      }
    }
    bp <- blk[["bp"]]$read()
    if (length(bp) == 0) {
      af_by_blk[[i]] <- numeric(0)
      next
    }
    a1 <- blk[["a1"]]$read()
    a2 <- blk[["a2"]]$read()
    if (verbose) {
      message(sprintf("chr%d %s: %d SNPs", chr, blk_names[i], length(bp)))
    }
    af_by_blk[[i]] <- .block_af_from_reference(
      chr = chr, bp = bp, a1 = a1, a2 = a2, label = label,
      reference_index_file = reference_index_file,
      reference_data_file = reference_data_file,
      reference_pop_desc_file = reference_pop_desc_file,
      sample_keep = sample_keep,
      where = sprintf("%s/%s", h5_path, blk_names[i])
    )
  }

  for (i in seq_along(blk_names)) {
    blk <- h5[[blk_names[i]]]
    if (blk$exists("af")) blk$link_delete("af")
    blk[["af"]] <- af_by_blk[[i]]
  }
  if (h5$attr_exists("af_allele")) h5$attr_delete("af_allele")
  .h5_write_attr(h5, "af_allele", "a1")

  data.frame(chr = chr, n_blocks = length(blk_names),
    n_snps = sum(lengths(af_by_blk)))
}

# Frequency of a1 for the given block SNPs, in the given order. Matches
# computeSuperPopLDWindow's af1pop: dosage sum over 2 x non-missing count.
.block_af_from_reference <- function(chr, bp, a1, a2, label, reference_index_file,
                                     reference_data_file, reference_pop_desc_file,
                                     sample_keep, where) {
  args <- list(
    chr = chr,
    start_bp = min(bp),
    end_bp = max(bp),
    superpopulation_label = label,
    reference_index_file = reference_index_file,
    reference_data_file = reference_data_file,
    reference_pop_desc_file = reference_pop_desc_file,
    keep_bp = unique(as.integer(bp))
  )
  if (!is.null(sample_keep)) args$sample_keep <- sample_keep
  g <- do.call(readSuperPopGenotypes, args)

  ref_key <- paste(g$snplist$bp, g$snplist$a1, g$snplist$a2, sep = ":")
  pos <- match(paste(bp, a1, a2, sep = ":"), ref_key)
  if (anyNA(pos)) {
    stop(sprintf("%s: %d SNP(s) not found in the reference by (bp, a1, a2), e.g. bp %s.",
      where, sum(is.na(pos)), bp[which(is.na(pos))[1]]), call. = FALSE)
  }

  geno <- g$genotypes[, pos, drop = FALSE]
  n_obs <- colSums(!is.na(geno))
  if (any(n_obs == 0)) {
    stop(sprintf("%s: %d SNP(s) have no non-missing genotypes.", where, sum(n_obs == 0)), call. = FALSE)
  }
  as.numeric(colSums(geno, na.rm = TRUE) / (2 * n_obs))
}
