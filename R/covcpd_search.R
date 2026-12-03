# Internal helpers of covcpd(): permutation statistics.

# Permutation statistics (columns: statistic, split, permutation index, end point). The permutations are drawn first
# and evaluated in contiguous blocks, so the result is the same for any ncores.
.perm_stats <- function(X, searchx, start = 1, nt2 = 4, minband = 20, nperm = 100, ncores = 1L){
  perms <- drawPerms(nrow(X), nperm)
  ncores <- as.integer(ncores)
  if (ncores > 1L && .Platform$OS.type != "windows" && nperm >= ncores){
    idx <- parallel::splitIndices(nperm, ncores)
    res <- parallel::mclapply(idx, function(ii){
      CLXPermHierGiven(X, searchx, start, nt2, minband, perms[, ii, drop = FALSE], ii - 1L)
    }, mc.cores = ncores, mc.set.seed = FALSE, mc.preschedule = FALSE)
    # a worker that errors returns a try-error; one that is killed returns NULL
    bad <- vapply(res, function(r) is.null(r) || inherits(r, "try-error"), logical(1))
    if (any(bad)){
      r <- res[[which(bad)[1]]]
      msg <- if (is.null(r)) "a worker returned no result (killed?)" else conditionMessage(attr(r, "condition"))
      stop("covcpd permutations: ", msg)
    }
    out <- do.call(rbind, res)
    if (nrow(out) != nperm * length(searchx) * (nt2 + 1L)) stop("covcpd permutations: incomplete result (", nrow(out), " rows)")
    out
  } else {
    CLXPermHierGiven(X, searchx, start, nt2, minband, perms, seq_len(nperm) - 1L)
  }
}
