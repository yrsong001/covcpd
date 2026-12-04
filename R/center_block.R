#' Remove mean changes before covcpd (recommended)
#'
#' covcpd looks for changes in gene-gene covariance, but a change in mean expression alone can also look like a
#' covariance change. We recommend removing mean changes first: find mean change points with any method (for example
#' `ecp::e.divisive()`); the change points split the cells into blocks. Pass the blocks to this function and run
#' [covcpd()] on its output.
#'
#' Within each block, each gene's values are replaced by normal scores of their ranks (ties broken at random),
#' scaled to mean 0 and standard deviation 1 and multiplied by 1e6 (covcpd truncates its input to integers, so the
#' scaling keeps the scores distinct). A gene that is constant within a block is set to 0 there; covcpd then leaves
#' its gene pairs out wherever it is constant.
#'
#' @param X matrix, genes by cells, cells ordered by pseudotime (the same matrix you would give to [covcpd()]).
#' @param blocks the block of each cell: a vector of labels of length `ncol(X)` (cells with the same label form
#'   one block), or the change point locations as returned in `ecp::e.divisive()$estimates` (block starts,
#'   ending with `ncol(X) + 1`).
#' @param seed if not NULL, `set.seed(seed)` is called first, so the random tie-breaking can be reproduced.
#' @return a matrix of the same size as X, ready for [covcpd()].
#' @examples
#' \dontrun{
#' # X: genes by cells, cells ordered by pseudotime
#' cp <- ecp::e.divisive(t(X), alpha = 1)$estimates   # any mean change-point method can be used here
#' Xc <- center_block(X, cp, seed = 1)
#' set.seed(2)
#' res <- covcpd(Xc, k = 30, nperm = 500)
#' res$cps
#' }
#' @export
center_block <- function(X, blocks, seed = NULL){
  X <- as.matrix(X)
  if (!is.numeric(X) || anyNA(X)) stop("X must be a numeric matrix (genes by cells) without missing values")
  n <- ncol(X)
  if (length(blocks) != n){   # change point locations: block starts, ending with n + 1
    cp <- sort(unique(c(1, blocks, n + 1)))
    if (any(cp < 1 | cp > n + 1 | cp != round(cp))) stop("blocks: give one label per cell, or change point locations in 1..ncol(X) + 1")
    blocks <- findInterval(seq_len(n), cp)
  }
  score <- function(x){
    if (all(x == x[1])) return(0 * x)
    z <- qnorm(rank(x, ties.method = "random") / (length(x) + 1))
    (z - mean(z)) / sd(z) * 1e6
  }
  if (!is.null(seed)) set.seed(seed)
  out <- X
  for (g in unique(blocks)){
    cells <- which(blocks == g)
    for (j in seq_len(nrow(X))) out[j, cells] <- score(X[j, cells])
  }
  out
}
