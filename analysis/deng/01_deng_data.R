# Deng et al. (2014): read counts of the 268 embryo-stage single cells (zygote to late blastocyst) and their Slingshot
# pseudotime.
#
# Input:  raw/ = GSE45719_RAW.tar from GEO, extracted (https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE45719)
# Output: deng_counts.rds        read counts, genes x 268 cells
#         deng_cells_rebuilt.csv cells in Slingshot order (compare with inputs/deng_cells.csv, the order used in the paper)
#
# The paper's cell order (inputs/deng_cells.csv) was made with this script under R 4.6.1 and slingshot 2.20.0; other
# versions can give a slightly different pseudotime. The counts do not depend on versions.
suppressPackageStartupMessages(library(slingshot))

stages <- c("zy", "early2cell", "mid2cell", "late2cell", "4cell", "8cell", "16cell", "earlyblast", "midblast", "lateblast")

# ---- 1. read counts of the embryo-stage single cells
# File names are GSM<id>_<cell>_expression.txt.gz. Split and pooled samples, C57 two-cell cells, liver and fibroblast
# samples do not match any pattern below and are left out.
files <- list.files("raw", "_expression\\.txt\\.gz$")
cell <- sub("^GSM[0-9]+_", "", sub("_expression\\.txt\\.gz$", "", files))
pattern <- c(zy = "^zy[0-9]+$", early2cell = "^early2cell(_0r)?_", mid2cell = "^mid2cell(_0r)?_",
             late2cell = "^late2cell_", `4cell` = "^4cell_", `8cell` = "^8cell_[0-9]+-[0-9]+(_smartseq2)?$",
             `16cell` = "^16cell_[0-9]+-[0-9]+$", earlyblast = "^earlyblast_", midblast = "^midblast_",
             lateblast = "^lateblast_")
stage <- rep(NA_character_, length(files))
for (s in names(pattern)) stage[grepl(pattern[[s]], cell)] <- s
keep <- !is.na(stage)
files <- files[keep]; cell <- cell[keep]; stage <- stage[keep]

read_cell <- function(f) read.delim(gzfile(file.path("raw", f)), check.names = FALSE, stringsAsFactors = FALSE)
genes <- read_cell(files[1])[[1]]
counts <- matrix(0, length(genes), length(files), dimnames = list(genes, cell))
for (j in seq_along(files)) {
  d <- read_cell(files[j])
  stopifnot(identical(d[[1]], genes))
  counts[, j] <- d$reads
}
counts <- counts[!duplicated(genes), ]   # 527 gene symbols occur twice; keep the first row -> 22,431 genes
stopifnot(ncol(counts) == 268, nrow(counts) == 22431)
saveRDS(counts, "deng_counts.rds")

# ---- 2. Slingshot pseudotime: log2 CPM, 500 most variable genes, first 2 principal components, stage labels as
# clusters, starting at the zygote. Cells on several lineages get the weight-averaged pseudotime.
logcpm <- log2(t(t(counts) / colSums(counts)) * 1e6 + 1)
top <- order(-apply(logcpm, 1, var))[1:500]
pcs <- prcomp(t(logcpm[top, ]), center = TRUE, scale. = FALSE)$x[, 1:2]
sl <- slingshot(pcs, clusterLabels = stage, start.clus = "zy")
pt <- slingPseudotime(sl); w <- slingCurveWeights(sl)
pseudotime <- rowSums(pt * w, na.rm = TRUE) / rowSums(w * !is.na(pt))

o <- order(pseudotime)
out <- data.frame(position = seq_along(o), cell = cell[o], stage = stage[o], pseudotime = pseudotime[o])
write.csv(out, "deng_cells_rebuilt.csv", row.names = FALSE)
paper <- read.csv("inputs/deng_cells.csv")
cat("Spearman correlation of pseudotime with stage:", round(cor(pseudotime, match(stage, stages), method = "spearman"), 3), "\n")
cat("cell order identical to inputs/deng_cells.csv:", identical(out$cell, paper$cell), "\n")
