# The 29 signaling pathways of the Deng analysis, from the gskb package (mouse gene sets).
#
# Input:  gskb 1.22.0 (removed from current Bioconductor; install from the Bioconductor 3.12 archive:
#         R CMD INSTALL gskb_1.22.0.tar.gz)
# Output: deng_pathways_rebuilt.tsv (compare with inputs/deng_pathways.tsv, the list used in the paper)
#
# Pathways whose names contain one of the keywords and that have more than 50 and fewer than 1000 genes. This gives 30
# entries; entry 28 repeats entry 21 (the keyword "RHO" also matches "RHODOPSIN"), so 29 pathways are analysed. The id
# of a pathway is its position among the 30 entries; it is also the pathway's random seed in 03_deng_covcpd.R.
suppressPackageStartupMessages(library(gskb))
data("mm_pathway")

keywords <- c("Fgf", "Hedgehog", "Wnt", "Notch", "TGF", "JAK_STAT", "TYROSINE_KINASE", "RHO", "GPCR", "ESTROGEN_RECEPTOR")
hits <- unlist(lapply(keywords, function(k) grep(k, names(mm_pathway), ignore.case = TRUE, value = TRUE)))
genes <- lapply(mm_pathway[hits], function(x) x[-c(1, 2)])   # the first two entries are the set's name and source
genes <- genes[lengths(genes) > 50 & lengths(genes) < 1000]
stopifnot(length(genes) == 30)

id <- which(!duplicated(names(genes)))
out <- data.frame(id = id, pathway = names(genes)[id],
                  genes = unname(vapply(genes[id], function(g) paste(unique(g), collapse = ","), "")))
write.table(out, "deng_pathways_rebuilt.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
paper <- read.delim("inputs/deng_pathways.tsv")
cat(nrow(out), "pathways; identical to inputs/deng_pathways.tsv:", identical(out, paper), "\n")
