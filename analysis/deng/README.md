# Deng et al. (2014) mouse preimplantation embryos

Reproduces the Deng analysis of the paper: Figure 4, Figure S8 and the numbers in the text. 268 single cells from
zygote to late blastocyst (GEO GSE45719), ordered by Slingshot pseudotime; covcpd is run separately on the genes of each
of 29 signaling pathways.

## Steps

Run every step from this folder.

| Step | Script | Output |
|---|---|---|
| 1. Read counts of the 268 cells; Slingshot pseudotime | `01_deng_data.R` | `deng_counts.rds`, `deng_cells_rebuilt.csv` |
| 2. The 29 pathways (gskb) | `02_deng_pathways.R` | `deng_pathways_rebuilt.tsv` |
| 3. covcpd on one pathway; all 29 with `sbatch run_deng.sh` | `03_deng_covcpd.R <id> [ncores]` | `results/deng_<id>.rds` |
| 4. Numbers in the text, Figure 4, Figure S8 | `04_deng_figures.R` | `deng_results.csv`, `figures/` |

Step 3 for one pathway: genes of the pathway detected in more than 3 cells, cells in Slingshot order; mean change points
by `ecp::e.divisive(alpha = 1, min.size = 20)`; mean changes removed with `center_block()`; then
`covcpd(k = 20, maxseg = 7, search_by = 2, nperm = 1000)`.

`inputs/` holds the cell order and the pathway gene lists used in the paper. Steps 1 and 2 made them and report
whether a rebuild gives the same: the Slingshot pseudotime can change with the Slingshot version, and gskb is no longer
in Bioconductor.

## Rerun

```bash
mkdir -p raw logs && tar -xf GSE45719_RAW.tar -C raw   # GSE45719_RAW.tar from GEO GSE45719
Rscript 01_deng_data.R
Rscript 02_deng_pathways.R                            # optional: needs gskb 1.22.0
sbatch run_deng.sh                                    # 29 tasks, 8 cores each, 1 to 8 minutes per task
Rscript 04_deng_figures.R
```

Seeds, fixed per pathway id: ecp `id`, tie-breaking in `center_block()` `id + 50000`, permutations `id + 300000`.
Results do not depend on the number of cores.

## Expected output of step 4

```
genes per pathway: 51 to 284
change points: covcpd 34 (in 25 pathways), ecp 117; covcpd fewer than ecp in 29 of 29 pathways
pathways with a covcpd change point at mid2cell|late2cell: 18 of 25 with a change point
pathways with an ecp change point at late2cell|4cell: 28; at 16cell|blastocyst: 27
```

Figure 4: A = INOH_MM_TGF-BETA_SUPER_FAMILY_SIGNALING_PATHWAY_CANONICAL (110 genes; change point after cell 30),
B = NETPATH_MM_TGFBETA_RECEPTOR_SIGNALING_PATHWAY (213 genes; after cells 28 and 136).

## Software

| Step | Versions |
|---|---|
| 1 (pseudotime in `inputs/`) | R 4.6.1, slingshot 2.20.0 |
| 2 (`inputs/deng_pathways.tsv`) | gskb 1.22.0 |
| 3, 4 | R 4.4.0, covcpd 0.1.0 (this repository), ecp 3.1.6; ggplot2 4.0.3, ggbeeswarm 0.7.2, cowplot 1.2.0 |

## Checksums (md5)

```
3107c54589ef71b0269c4ef49e76dabb  inputs/deng_cells.csv
176dd4dd69b08cb0559ea5128908f97d  inputs/deng_pathways.tsv
93b645cc75d126f0e493e9072aa13928  deng_counts.rds   (written by R 4.4.0)
```
