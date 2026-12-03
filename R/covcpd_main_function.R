#' covcpd: detect covariance-based change points for scRNA-seq data
#'
#' Splits cells ordered by pseudotime into segments with different gene-gene covariance structure. Each interval is
#' searched for the split with the strongest covariance difference (Cai, Liu and Xia two-sample statistic on
#' rank-transformed segments) and split when its permutation-calibrated p-value is below the threshold; the search then
#' continues within the new segments.
#'
#' A change in mean expression alone can also look like a covariance change. We recommend removing mean changes first
#' with [center_segments()], using segments from any mean change-point method.
#'
#' @param X matrix, genes by cells, cells ordered by pseudotime. Raw counts, or the output of [center_segments()].
#'   Values are truncated to integers before ranking, so other non-count input should be scaled up first.
#' @param nperm number of permutations
#' @param siglvl significance level, default is 0.05
#' @param k the minimum number of cells in each segment, default is 30.
#' @param maxseg the maximum number of segments (default max(3, ceiling(ncol(X) / k))). If more intervals split in one
#'   round than allowed, the splits with the smallest p-values are kept.
#' @param verbose logical, whether to print out processing information. Default is TRUE.
#' @param search_by the number of cells between two consecutive candidate change points (default 2 for up to 500
#'   cells, 5 for up to 1000, ceiling(ncol(X) / 100) above). With search_by > 2 the best candidate is refined to the
#'   single cell; the decision uses the p-value on the candidate grid.
#' @param ncores number of worker processes for the permutations (forked; 1 on Windows). The result does not depend on
#'   ncores.
#' @return a list with
#'   cps: the estimated change point locations, including 1 and ncol(X).
#'   cps_order: the change points in the order they were detected.
#'   pvals: the minimum p-value of each searched interval.
#'   candtau: the best candidate split of each searched interval.
#'   pthresh: the p-value threshold learned by permutation.
#'   minpdist: the minimum p-values of the permutations, from which pthresh is taken.
#'   status: "ok", or "untestable" when the permutations leave too few testable gene pairs (then no change point is
#'   called and note gives the reason).
#' @export

covcpd <- function(X, nperm = 500, siglvl = 0.05, k = 30, maxseg = NULL, verbose = TRUE, search_by = NULL, ncores = 1L){
  X <- as.matrix(X)
  if (!is.numeric(X) || anyNA(X)) stop("X must be a numeric matrix (genes by cells) without missing values")
  n <- ncol(X)
  if(n/k < 3){
    k = round(n/3)
  }
  if(is.null(maxseg)){
    maxseg = max(3, ceiling(n/k))
  }
  if (is.null(search_by)){
    if(n>1000){
      search_by = ceiling(n/100)
    } else if(n>500){
      search_by = 5
    } else if(n <=500){
      search_by = 2
    }
  }

  #~~~~~~~~~~~~ 1. learn the Gumbel location mu and scale beta as functions of the segment lengths
  if (verbose){
    message("Start learning Gumbel distr. parameters mu and beta... \n")
  }
  by1 = 0.3

  nr =seq(1,(n-k)/k, by1)
  searchx = unique(c(round(n/(1+nr)), n - round(n/(1+nr))))
  searchx = searchx[order(searchx)]

  learngum.perm = .perm_stats(t(X), searchx = searchx, start = 1, nt2 = 4, minband = k, nperm = nperm, ncores = ncores)
  learngum.perm = as.data.frame(learngum.perm)
  learngum.perm$nratio = pmax(learngum.perm$V2, learngum.perm$V4-learngum.perm$V2)/pmin(learngum.perm$V2, learngum.perm$V4 - learngum.perm$V2)

  dtnullmed1 = aggregate(learngum.perm$V1, list(learngum.perm$nratio, learngum.perm$V4), median)
  dtnullvar1 = aggregate(learngum.perm$V1, list(learngum.perm$nratio, learngum.perm$V4), var)
  dtnullbeta1 = sqrt(6*dtnullvar1$x/pi^2)
  dtnullmu1  = dtnullmed1$x + dtnullbeta1*log(log(2))

  dtx1 = data.frame(mu = dtnullmu1, beta=dtnullbeta1, nratio = dtnullmed1$Group.1, n1n2 = dtnullmed1$Group.2)
  dtx1$nratio2 = dtx1$nratio^2
  dtx1$n1n2sq = (dtx1$n1n2)^2
  # a cell whose permutation statistics are all equal (e.g. no testable gene pair) has scale 0 and is left out
  okc = is.finite(dtx1$mu) & is.finite(dtx1$beta) & dtx1$beta > 0
  if (sum(okc) < 5) return(.covcpd_untestable(n, "fewer than 5 permutation cells with a positive Gumbel scale (no testable gene pairs?)"))
  dtx1 = dtx1[okc, ]

  lm1 = lm(mu ~ nratio + nratio2 + n1n2 + n1n2sq, data = dtx1)
  lm2 = lm(log(beta) ~ nratio + nratio2 + n1n2 + n1n2sq, data = dtx1)   # log scale: the predicted scale stays positive

  # ~~~~~~~~~~~~~~~ 2. learn the p-value threshold
  if (verbose){
    message("Start learning type-I error threshold by permutation... \n")
  }
  searchx = seq(k,(n-1 - k), by = search_by)
  learnp.perm = .perm_stats(t(X), searchx = searchx, start = 1, nt2 = 4, minband = k, nperm = nperm, ncores = ncores)
  learnp.perm = as.data.frame(learnp.perm)
  learnp.perm$nratio = pmax(learnp.perm$V2, learnp.perm$V4-learnp.perm$V2)/pmin(learnp.perm$V2, learnp.perm$V4 - learnp.perm$V2)
  newdt = data.frame(nratio = learnp.perm$nratio, n1n2 = learnp.perm$V4)
  newdt$nratio2 = newdt$nratio^2
  newdt$n1n2sq = (newdt$n1n2)^2
  est_mu = predict(lm1, newdata = newdt)
  est_beta = exp(predict(lm2, newdata = newdt))

  learnp.perm$pgum = .gumbel_upper(learnp.perm$V1, est_mu, est_beta)
  learnp_acrosst2 = aggregate(learnp.perm$pgum, list(t1 = learnp.perm$V2, permindex = learnp.perm$V3), min)
  learnp_acrossperm = aggregate(learnp_acrosst2$x, list(learnp_acrosst2$permindex), min)
  pthresh = quantile(learnp_acrossperm$x, siglvl)

  # ~~~~~~~~~~~~~~~ 3. search
  if (verbose){
    message("Start searching for change points... \n")
  }
  .covcpd_search(X = X, n = n, k = k, maxseg = maxseg, search_by = search_by, lm1 = lm1, lm2 = lm2,
                 pthresh = pthresh, minpdist = learnp_acrossperm$x)
}
