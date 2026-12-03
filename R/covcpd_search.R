# Internal helpers of covcpd(): permutation statistics and the change-point search.
#
# The search tests the same split points and end points the permutation threshold was learned on: in an interval
# [a, b], splits s = a + k - 1, a + k - 1 + search_by, ..., b - 1 - k (segment 1 = cells a..s) and end points
# s + k + step * j, j = 0..4, step = max(floor((b - a + 3 - (s - a + 1) - k) / 4), 2), capped at b.
# The decision uses the grid's minimum p-value; with search_by > 2, the cells around the best grid point are then
# tested only to place the change point (at least k cells from both interval ends).
# The threshold is learned once, on the whole data under no change; p-values of later splits are not adjusted.

.gumbel_upper <- function(stat, mu, beta) -expm1(-exp(-(stat - mu) / beta))   # 1 - pgumbel, stable in the upper tail

.covcpd_untestable <- function(n, why) list(cps = c(1, n), cps_order = c(1, n), pvals = NULL, candtau = NULL,
                                            pthresh = NA_real_, minpdist = NULL, status = "untestable", note = why)

# Permutation statistics (columns: statistic, split, permutation index, end point). The permutations are drawn first
# and evaluated in contiguous blocks, so the result is the same for any ncores.
.perm_stats <- function(X, searchx, start = 1, nt2 = 4, minband = 20, nperm = 100, ncores = 1L){
  perms <- drawPerms(nrow(X), nperm)
  ncores <- as.integer(ncores)
  if (ncores > 1L && .Platform$OS.type != "windows" && nperm >= ncores){
    idx <- parallel::splitIndices(nperm, ncores)
    res <- parallel::mclapply(idx, function(ii){
      CLXPermHierNPN1S(X, searchx, start, nt2, minband, perms[, ii, drop = FALSE], ii - 1L)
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
    CLXPermHierNPN1S(X, searchx, start, nt2, minband, perms, seq_len(nperm) - 1L)
  }
}

.covcpd_search <- function(X, n, k, maxseg, search_by, lm1, lm2, pthresh, minpdist){
  prep1 <- function(Xs){ d <- npnDegenerate(Xs); list(P = clxParts(getMatNPN1S(Xs)), d = d) }
  stat2 <- function(o1, Xs2) testCov_skip(o1$P$S, o1$P$V, o1$P$n, o1$d, Xs2)$CLX
  gum <- function(n1, n2){
    nr <- max(n1, n2) / min(n1, n2); nd <- data.frame(nratio = nr, nratio2 = nr^2, n1n2 = n1 + n2, n1n2sq = (n1 + n2)^2)
    b <- exp(predict(lm2, newdata = nd))
    if (!is.finite(b) || b <= 0) stop("covcpd: predicted Gumbel scale is not finite")
    c(predict(lm1, newdata = nd), b)
  }
  ends_for <- function(a, b, s){ nl <- b - a + 1; sl <- s - a + 1; step <- max(floor((nl + 2 - sl - k) / 4), 2)
    unique(a - 1 + pmin(sl + k + step * (0:4), nl)) }
  eval_split <- function(a, b, s){
    o1 <- prep1(t(X[, a:s, drop = FALSE])); n1 <- s - a + 1; bestp <- 1; dev <- -Inf
    for (e in ends_for(a, b, s)){
      st <- stat2(o1, t(X[, (s + 1):e, drop = FALSE])); g <- gum(n1, e - s); pg <- .gumbel_upper(st, g[1], g[2])
      bestp <- min(bestp, pg); dev <- max(dev, abs(st - g[1]))
    }
    list(p = bestp, dev = dev)
  }
  search_interval <- function(a, b){
    grid <- seq(a + k - 1, b - 1 - k, by = search_by)
    ev <- lapply(grid, function(s) eval_split(a, b, s))
    ps <- vapply(ev, `[[`, 0, "p"); dv <- vapply(ev, `[[`, 0, "dev")
    minp <- min(ps); w <- which(ps == minp); tau0 <- grid[w[which.max(dv[w])]]
    if (search_by > 2 && length(grid) > 5){   # fine-tuning: location only
      cand <- seq(max(tau0 - search_by, a + k - 1), min(tau0 + search_by, b - k))
      evc <- lapply(cand, function(s) eval_split(a, b, s)); pc <- vapply(evc, `[[`, 0, "p"); dc <- vapply(evc, `[[`, 0, "dev")
      wc <- which(pc == min(pc)); tau0 <- cand[wc[which.max(dc[wc])]]
    }
    list(minp = minp, tau0 = tau0)
  }
  cps <- c(1, n); cps_order <- c(1, n); pvec <- NULL; candtau <- NULL; done <- list()
  repeat {
    nseg <- length(cps) - 1
    if (nseg >= maxseg) break
    new <- NULL
    for (jj in seq_len(length(cps) - 1)){
      a <- if (cps[jj] > 1) cps[jj] + 1 else 1; b <- cps[jj + 1]
      if ((b - a) <= 2 * k) next
      key <- paste(a, b)
      if (!is.null(done[[key]])) next                       # searched in an earlier round, no split found there
      r <- search_interval(a, b)
      pvec <- c(pvec, r$minp); candtau <- c(candtau, r$tau0)
      if (r$minp < pthresh) new <- rbind(new, c(r$tau0, r$minp)) else done[[key]] <- TRUE
    }
    if (is.null(new)) break
    allowed <- maxseg - nseg
    if (nrow(new) > allowed) new <- new[order(new[, 2])[seq_len(allowed)], , drop = FALSE]
    cps_order <- c(cps_order, new[, 1]); cps <- sort(unique(c(cps, new[, 1])))
  }
  list(cps = cps, cps_order = cps_order, pvals = pvec, candtau = candtau, pthresh = pthresh, minpdist = minpdist, status = "ok")
}
