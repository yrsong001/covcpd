# Deng analysis: the numbers quoted in the paper, Figure 4 and Figure S8.
#
# Input:  results/deng_<id>.rds (03_deng_covcpd.R, all 29 pathways), inputs/deng_cells.csv
# Output: deng_results.csv (one row per pathway), figures/Fig4_deng.pdf, figures/FigS8_deng.pdf
suppressPackageStartupMessages({ library(ggplot2); library(ggbeeswarm); library(cowplot) })

stages <- c("zy", "early2cell", "mid2cell", "late2cell", "4cell", "8cell", "16cell", "earlyblast", "midblast", "lateblast")
colors <- setNames(c("#4E79A7", "#F28E2B", "#E15759", "#76B7B2", "#59A14F", "#EDC948", "#B07AA1", "#FF9DA7", "#9C755F",
                     "#BAB0AC"), stages)   # Tableau 10, as in the original figure
cells <- read.csv("inputs/deng_cells.csv")
stage <- factor(cells$stage, stages)
n <- nrow(cells)
res <- lapply(list.files("results", "^deng_[0-9]+\\.rds$", full.names = TRUE), readRDS)
stopifnot(length(res) == 29)
names(res) <- vapply(res, `[[`, "", "pathway")

# ---- stage transition at the boundary between cells b and b + 1: majority stage of the 10 cells on each side
# (ties go to the earlier stage). A covcpd change point c is the last cell before the change (b = c); an ecp
# estimate e is the first cell after it (b = e - 1).
majority <- function(i) { i <- i[i >= 1 & i <= n]; stages[which.max(table(stage[i]))] }
transition <- function(b) {
  before <- majority((b - 9):b); after <- majority((b + 1):(b + 10))
  if (before == after) paste("within", before) else paste0(before, "|", after)
}
tab <- data.frame(id = vapply(res, `[[`, 0, "id"), pathway = names(res), genes = vapply(res, `[[`, 0, "ngene"),
                  ecp = vapply(res, function(r) paste(r$ecp, collapse = ";"), ""),
                  covcpd = vapply(res, function(r) paste(r$covcpd, collapse = ";"), ""),
                  covcpd_transition = vapply(res, function(r) paste(vapply(r$covcpd, transition, ""), collapse = ";"), ""))
write.csv(tab, "deng_results.csv", row.names = FALSE)

n_cov <- lengths(lapply(res, `[[`, "covcpd")); n_ecp <- lengths(lapply(res, `[[`, "ecp"))
ecp_transition <- lapply(res, function(r) vapply(r$ecp - 1, transition, ""))
cat(sprintf("genes per pathway: %d to %d\n", min(tab$genes), max(tab$genes)))
cat(sprintf("change points: covcpd %d (in %d pathways), ecp %d; covcpd fewer than ecp in %d of %d pathways\n",
            sum(n_cov), sum(n_cov > 0), sum(n_ecp), sum(n_cov < n_ecp), length(res)))
cat(sprintf("pathways with a covcpd change point at mid2cell|late2cell: %d of %d with a change point\n",
            sum(grepl("mid2cell|late2cell", tab$covcpd_transition, fixed = TRUE)), sum(n_cov > 0)))
cat(sprintf("pathways with an ecp change point at late2cell|4cell: %d; at 16cell|blastocyst: %d\n",
            sum(vapply(ecp_transition, function(t) "late2cell|4cell" %in% t, NA)),
            sum(vapply(ecp_transition, function(t) any(grepl("^16cell\\|.*blast$", t)), NA))))

# ---- Figure 4: cells in Slingshot order by embryo stage; covcpd change points as blue dashed lines
panel <- function(r) {
  g <- ggplot(data.frame(ptime = seq_len(n), ct = stage), aes(x = ptime, y = ct, colour = ct)) +
    geom_quasirandom(orientation = "y", size = 1) +
    scale_color_manual(values = colors, drop = FALSE) + theme_classic(base_size = 10) +
    theme(legend.position = "none", plot.title = element_text(size = 9)) +
    labs(x = "Slingshot pseudotime order", y = "Subgroups",
         title = sprintf("Deng et al. (2014): %s (%d genes)", r$pathway, r$ngene))
  if (length(r$covcpd)) g <- g + geom_vline(xintercept = sort(r$covcpd), color = "blue", linetype = "longdash")
  g
}
dir.create("figures", showWarnings = FALSE)
pdf("figures/Fig4_deng.pdf", width = 7.8, height = 6.4)
print(plot_grid(panel(res[["INOH_MM_TGF-BETA_SUPER_FAMILY_SIGNALING_PATHWAY_CANONICAL"]]),
                panel(res[["NETPATH_MM_TGFBETA_RECEPTOR_SIGNALING_PATHWAY"]]),
                ncol = 1, labels = c("A", "B"), label_size = 11))
invisible(dev.off())

# ---- Figure S8: change points of all 29 pathways, ecp and covcpd, with the embryo stage of each cell below
histogram <- function(x, title) ggplot(data.frame(cp = x), aes(cp)) + geom_histogram(bins = 54) +
  xlab("Change point candidates") + scale_x_continuous(limits = c(0, 270)) + ggtitle(title)
strip <- ggplot(data.frame(x = seq_len(n), s = stage), aes(x, 1, fill = s)) + geom_tile() +
  scale_fill_manual(values = colors, drop = FALSE, name = NULL) + scale_x_continuous(limits = c(0, 270)) +
  labs(x = "Slingshot pseudotime order", y = NULL, title = "Embryo stage of each cell") +
  theme_gray() + theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), panel.grid = element_blank(),
                       legend.position = "bottom", legend.key.size = unit(0.3, "cm"), legend.text = element_text(size = 7)) +
  guides(fill = guide_legend(nrow = 1))
pdf("figures/FigS8_deng.pdf", width = 6, height = 6.3)
print(plot_grid(histogram(unlist(lapply(res, `[[`, "ecp")), "ecp result, 29 pathways"),
                histogram(unlist(lapply(res, `[[`, "covcpd")), "covcpd result, 29 pathways"),
                strip, ncol = 1, rel_heights = c(1, 1, 0.55), align = "v", axis = "lr"))
invisible(dev.off())
