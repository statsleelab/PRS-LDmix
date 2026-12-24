#' Mix one LD block across populations
#'
#' Combines K populations' LD (correlation) matrices for the same SNPs into one
#' mixed LD matrix, with mixing proportions \code{w}. Three estimators:
#'
#' \describe{
#'   \item{\code{"linear"}}{The current PRS-LDmix mix, \eqn{\sum_k w_k R_k}.
#'     Allele frequencies are not used.}
#'   \item{\code{"cov"}}{Within-population mix on the covariance scale: each
#'     \eqn{R_k} is turned into a genotype covariance with that population's
#'     SNP standard deviations, \eqn{D_k R_k D_k}, the covariances are
#'     averaged with weights \eqn{w_k}, and the result is re-standardized to a
#'     correlation. Differs from \code{"linear"} when a SNP's variance differs
#'     across populations.}
#'   \item{\code{"full"}}{\code{"cov"} plus the between-population term from
#'     DISTMIX, \eqn{\sum_k w_k (\mu_k - \bar\mu)(\mu_k - \bar\mu)^T}, where
#'     \eqn{\mu_k = 2 p_k} is population k's mean genotype and
#'     \eqn{\bar\mu = \sum_k w_k \mu_k}, before re-standardizing. This
#'     models the LD of a sample pooled from the K populations in proportions
#'     \code{w}: exactly with actual genotype variances (see below),
#'     approximately with the default Hardy-Weinberg variances.}
#' }
#'
#' All populations must use the same SNP order and the same coded allele
#' (\code{af_list} is the frequency of that allele). If every matrix in
#' \code{R_list} has row names, they must be identical; if \code{af_list} or
#' \code{geno_var_list} vectors are named, the names must match too. Flipping a SNP's coded
#' allele in every population flips the sign of its row and column in the
#' result, for every method, so allele flips can be applied before or after
#' mixing.
#'
#' The SNP standard deviations default to the Hardy-Weinberg value
#' \eqn{\sqrt{2 p (1 - p)}}, which is all a panel stores. With
#' \code{geno_var_list} set to each population's actual genotype variances
#' (computed with denominator \eqn{n_k}) and \code{af_list} to half its
#' genotype means, \code{"full"} reproduces the pooled-sample correlation
#' exactly when \code{w} is the sample-size fractions.
#'
#' A SNP with zero variance in population k contributes nothing to that
#' population's within term, whatever its entries in \code{R_k} (they are
#' multiplied by a zero standard deviation), so any finite placeholder works
#' there, e.g. 0 off the diagonal. Under \code{"full"} a SNP fixed for
#' different alleles in different populations still has positive pooled
#' variance; only a SNP with zero pooled variance is an error.
#'
#' @param R_list List of K p x p LD (correlation) matrices: finite, symmetric,
#'   unit diagonal, entries in [-1, 1].
#' @param af_list List of K length-p allele-frequency vectors. Required for
#'   \code{"cov"} and \code{"full"}; ignored for \code{"linear"}.
#' @param w Length-K mixing proportions: non-negative, summing to 1.
#' @param method One of \code{"linear"}, \code{"cov"}, \code{"full"}.
#' @param geno_var_list Optional list of K length-p genotype variances, used in
#'   place of \eqn{2 p (1 - p)}.
#'
#' @return The p x p mixed LD matrix, with the dimnames of \code{R_list[[1]]}.
#' @export
mix_ld_block <- function(R_list, af_list = NULL, w, method = c("linear", "cov", "full"),
                         geno_var_list = NULL) {
  method <- match.arg(method)
  .validate_mix_ld_args(R_list, af_list, w, method, geno_var_list)
  K <- length(R_list)

  if (method == "linear") {
    out <- Reduce(`+`, Map(function(R, wk) wk * R, R_list, w))
    return(.symmetrize(out, R_list[[1]]))
  }

  mu <- lapply(af_list, function(p) 2 * p)
  v <- if (is.null(geno_var_list)) lapply(af_list, function(p) 2 * p * (1 - p)) else geno_var_list

  # Within term: sum_k w_k D_k R_k D_k.
  S <- Reduce(`+`, Map(function(R, vk, wk) wk * R * tcrossprod(sqrt(vk)), R_list, v, w))

  if (method == "full") {
    mu_bar <- Reduce(`+`, Map(function(m, wk) wk * m, mu, w))
    S <- S + Reduce(`+`, Map(function(m, wk) wk * tcrossprod(m - mu_bar), mu, w))
  }

  s <- sqrt(diag(S))
  if (any(!is.finite(s)) || any(s <= 0)) {
    stop(sprintf("%d SNP(s) have zero pooled variance (fixed for the same allele in every population with w > 0).",
      sum(!(is.finite(s) & s > 0))), call. = FALSE)
  }
  out <- S / tcrossprod(s)
  diag(out) <- 1
  .symmetrize(out, R_list[[1]])
}

.symmetrize <- function(M, template) {
  M <- (M + t(M)) / 2
  dimnames(M) <- dimnames(template)
  M
}

.validate_mix_ld_args <- function(R_list, af_list, w, method, geno_var_list) {
  if (!is.list(R_list) || length(R_list) == 0) {
    stop("'R_list' must be a non-empty list of LD matrices.", call. = FALSE)
  }
  K <- length(R_list)
  p <- nrow(R_list[[1]])
  for (k in seq_len(K)) {
    R <- R_list[[k]]
    if (!is.matrix(R) || !is.numeric(R) || nrow(R) != p || ncol(R) != p) {
      stop(sprintf("R_list[[%d]] must be a numeric %d x %d matrix.", k, p, p), call. = FALSE)
    }
    if (any(!is.finite(R))) stop(sprintf("R_list[[%d]] has missing or non-finite values.", k), call. = FALSE)
    if (max(abs(R - t(R))) > 1e-8) stop(sprintf("R_list[[%d]] is not symmetric.", k), call. = FALSE)
    if (max(abs(diag(R) - 1)) > 1e-6) stop(sprintf("R_list[[%d]] does not have a unit diagonal.", k), call. = FALSE)
    if (max(abs(R)) > 1 + 1e-8) stop(sprintf("R_list[[%d]] has entries outside [-1, 1].", k), call. = FALSE)
  }
  snp_names <- lapply(R_list, rownames)
  if (all(!vapply(snp_names, is.null, logical(1)))) {
    for (k in seq_len(K)[-1]) {
      if (!identical(snp_names[[k]], snp_names[[1]])) {
        stop(sprintf("R_list[[%d]] has different SNPs or SNP order from R_list[[1]].", k), call. = FALSE)
      }
    }
  }
  if (!is.numeric(w) || length(w) != K || anyNA(w)) {
    stop(sprintf("'w' must be %d mixing proportions.", K), call. = FALSE)
  }
  if (any(w < 0)) stop("'w' must be non-negative.", call. = FALSE)
  if (abs(sum(w) - 1) > 1e-6) stop(sprintf("'w' must sum to 1 (it sums to %g).", sum(w)), call. = FALSE)

  check_vec_names <- function(x, what, k) {
    if (!is.null(names(x)) && !is.null(snp_names[[1]]) && !identical(names(x), snp_names[[1]])) {
      stop(sprintf("%s[[%d]] names do not match the SNPs of R_list[[1]].", what, k), call. = FALSE)
    }
  }
  if (method != "linear") {
    if (!is.list(af_list) || length(af_list) != K) {
      stop(sprintf("'af_list' must be a list of %d allele-frequency vectors for method '%s'.", K, method),
        call. = FALSE)
    }
    for (k in seq_len(K)) {
      a <- af_list[[k]]
      if (!is.numeric(a) || length(a) != p || anyNA(a) || any(a < 0 | a > 1)) {
        stop(sprintf("af_list[[%d]] must be %d frequencies in [0, 1].", k, p), call. = FALSE)
      }
      check_vec_names(a, "af_list", k)
    }
  }
  if (!is.null(geno_var_list)) {
    if (!is.list(geno_var_list) || length(geno_var_list) != K) {
      stop(sprintf("'geno_var_list' must be a list of %d variance vectors.", K), call. = FALSE)
    }
    for (k in seq_len(K)) {
      g <- geno_var_list[[k]]
      if (!is.numeric(g) || length(g) != p || any(!is.finite(g)) || any(g < 0)) {
        stop(sprintf("geno_var_list[[%d]] must be %d finite, non-negative variances.", k, p), call. = FALSE)
      }
      check_vec_names(g, "geno_var_list", k)
    }
  }
  invisible(TRUE)
}
