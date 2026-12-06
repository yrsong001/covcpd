# covcpd on one Deng pathway.
#
# Usage:  Rscript 03_deng_covcpd.R <id> [ncores]      (id from inputs/deng_pathways.tsv; run_deng.sh runs all 29)
# Input:  deng_counts.rds (01_deng_data.R), inputs/deng_cells.csv, inputs/deng_pathways.tsv
# Output: results/deng_<id>.rds
#
# Seeds, fixed per pathway: ecp seed = id; tie-breaking seed of center_block() = id + 50000; permutation seed =
# id + 300000. The result does not depend on ncores.
suppressPackageStartupMessages({ library(ecp); library(covcpd) })

args <- commandArgs(trailingOnly = TRUE)
id <- as.integer(args[1])
ncores <- if (length(args) > 1) as.integer(args[2]) else 1L

counts <- readRDS("deng_counts.rds")
cells <- read.csv("inputs/deng_cells.csv")                 # cells in Slingshot order
paths <- read.delim("inputs/deng_pathways.tsv")
pathway <- paths$pathway[paths$id == id]
genes <- strsplit(paths$genes[paths$id == id], ",")[[1]]

# genes of the pathway that are detected in more than 3 cells; cells in Slingshot order
X <- counts[toupper(rownames(counts)) %in% genes, cells$cell]
X <- X[rowSums(X > 0) > 3, ]

# 1. mean change points (ecp, divisive estimation, alpha = 1); estimates = block starts, ending with ncol(X) + 1
set.seed(id)
blocks <- e.divisive(t(X), min.size = 20)$estimates

# 2. remove the mean changes: normal scores of each gene's ranks within each block
Xc <- center_block(X, blocks, seed = id + 50000)

# 3. covariance change points
set.seed(id + 300000)
fit <- covcpd(Xc, k = 20, maxseg = 7, search_by = 2, nperm = 1000, verbose = FALSE, ncores = ncores)

res <- list(id = id, pathway = pathway, ngene = nrow(X),
            ecp = blocks[-c(1, length(blocks))],             # first cell of each new ecp block
            covcpd = setdiff(fit$cps, c(1, ncol(X))),        # last cell before each covcpd change point
            fit = fit)
dir.create("results", showWarnings = FALSE)
saveRDS(res, sprintf("results/deng_%02d.rds", id))
cat(sprintf("%2d %s: %d genes | ecp %s | covcpd %s\n", id, pathway, res$ngene,
            paste(res$ecp, collapse = ","), paste(res$covcpd, collapse = ",")))
