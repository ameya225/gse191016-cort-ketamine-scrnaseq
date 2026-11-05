#!/usr/bin/env Rscript
# =============================================================================
# 01_qc.R - load 20 CellRanger matrices, compute QC metrics, call doublets,
# filter, and produce Figure 1A-C + Table 1.
#   in : data/raw/<GSM>/*, data/raw/sample_sheet.tsv
#   out: data/processed/01_qc_filtered.rds  (Seurat object, raw counts)
#        data/processed/01_cell_qc_all.tsv.gz (per-barcode metrics + filter flags)
#        results/tables/Table1_sample_summary.tsv, QC_thresholds.tsv
#        results/figures/Fig1A_qc_before, Fig1B_qc_after, Fig1C_cell_retention
# =============================================================================
source("R/utils.R")
suppressPackageStartupMessages({ library(Seurat); library(scDblFinder); library(SingleCellExperiment); library(BiocParallel) })
set_seed(1)

ss <- fread("data/raw/sample_sheet.tsv")
ss[, `:=`(mouse_id = as.character(mouse_id))]

# ---- load ----------------------------------------------------------------------
objs <- lapply(seq_len(nrow(ss)), function(i) {
  s <- ss[i]
  m <- Read10X(file.path("data/raw", s$gsm), gene.column = 2)   # gene symbols (made unique)
  colnames(m) <- paste0(s$sample_id, "_", colnames(m))
  o <- CreateSeuratObject(m, project = s$sample_id, min.cells = 0, min.features = 0)
  for (k in c("gsm", "sample_id", "mouse_id", "region", "treatment", "group")) o[[k]] <- s[[k]]
  o
})
names(objs) <- ss$sample_id
stopifnot(length(unique(lapply(objs, rownames))) == 1)   # identical feature space
obj <- merge(objs[[1]], objs[-1])
obj <- JoinLayers(obj)
rm(objs); gc()
log_msg("loaded ", ncol(obj), " barcodes x ", nrow(obj), " genes")

obj[["percent_mt"]]   <- PercentageFeatureSet(obj, pattern = "^mt-")
obj[["percent_ribo"]] <- PercentageFeatureSet(obj, pattern = "^Rp[sl]\\d")
obj[["percent_hb"]]   <- PercentageFeatureSet(obj, pattern = "^Hb[ab]-")
md <- obj@meta.data
md$barcode <- rownames(md)

# ---- thresholds: hard floors + per-sample MAD upper bounds ----------------------
q <- CFG$qc
thr <- md %>% group_by(sample_id) %>% summarise(
  max_counts = 10^(median(log10(nCount_RNA)) + q$max_mads * mad(log10(nCount_RNA))),
  max_features = min(q$max_features_hard, 10^(median(log10(nFeature_RNA)) + q$max_mads * mad(log10(nFeature_RNA)))),
  .groups = "drop") %>%
  mutate(min_counts = q$min_counts, min_features = q$min_features,
         max_percent_mt = q$max_percent_mt, max_percent_ribo = q$max_percent_ribo)
md <- left_join(md, thr, by = "sample_id")
md$fail_low   <- md$nFeature_RNA < md$min_features | md$nCount_RNA < md$min_counts
md$fail_high  <- md$nFeature_RNA > md$max_features | md$nCount_RNA > md$max_counts
md$fail_mt    <- md$percent_mt > md$max_percent_mt
md$fail_ribo  <- md$percent_ribo > md$max_percent_ribo
md$pass_metric <- !(md$fail_low | md$fail_high | md$fail_mt | md$fail_ribo)

# ---- doublets: scDblFinder per sample on metric-passing cells -------------------
md$scDblFinder_class <- NA_character_; md$scDblFinder_score <- NA_real_
for (sid in unique(md$sample_id)) {
  cells <- md$barcode[md$sample_id == sid & md$pass_metric]
  sce <- SingleCellExperiment(list(counts = LayerData(obj, "counts")[, cells]))
  set.seed(CFG$seed)
  sce <- scDblFinder(sce, BPPARAM = SerialParam(RNGseed = CFG$seed))
  idx <- match(cells, md$barcode)
  md$scDblFinder_class[idx] <- as.character(sce$scDblFinder.class)
  md$scDblFinder_score[idx] <- sce$scDblFinder.score
  log_msg(sid, ": ", sum(sce$scDblFinder.class == "doublet"), "/", length(cells), " doublets")
}
md$fail_doublet <- !is.na(md$scDblFinder_class) & md$scDblFinder_class == "doublet"
md$pass <- md$pass_metric & (!q$remove_doublets | !md$fail_doublet)
fwrite(md, "data/processed/01_cell_qc_all.tsv.gz", sep = "\t")
save_tab(thr, "QC_thresholds_per_sample")
# evidence for the %mt threshold: library complexity by %mt bin
knee <- md %>% mutate(mt_bin = cut(percent_mt, c(-1, 5, 10, 15, 20, 30, 40, 60, 100))) %>%
  group_by(mt_bin) %>% summarise(n_barcodes = n(), median_genes = median(nFeature_RNA),
                                 median_umis = median(nCount_RNA), median_pct_ribo = median(percent_ribo))
save_tab(knee, "QC_mt_knee")

# ---- Figures 1A / 1B --------------------------------------------------------------
ord <- ss[order(region, group, mouse_id)]$sample_id
qc_long <- function(d) {
  d %>% dplyr::select(sample_id, region, group, nFeature_RNA, nCount_RNA, percent_mt, percent_ribo) %>%
    pivot_longer(c(nFeature_RNA, nCount_RNA, percent_mt, percent_ribo)) %>%
    mutate(sample_id = factor(sample_id, levels = ord),
           name = factor(name, levels = c("nFeature_RNA", "nCount_RNA", "percent_mt", "percent_ribo"),
                         labels = c("Genes per cell", "UMIs per cell", "% mitochondrial", "% ribosomal")))
}
hl <- data.frame(name = factor(c("Genes per cell", "UMIs per cell", "% mitochondrial", "% ribosomal"),
                               levels = c("Genes per cell", "UMIs per cell", "% mitochondrial", "% ribosomal")),
                 y = c(q$min_features, q$min_counts, q$max_percent_mt, q$max_percent_ribo))
qc_plot <- function(d, ttl) {
  ggplot(qc_long(d), aes(sample_id, value, fill = group)) +
    geom_violin(scale = "width", linewidth = 0.2, colour = "grey30") +
    geom_hline(data = hl, aes(yintercept = y), linetype = 2, colour = "firebrick", linewidth = 0.3) +
    facet_wrap(~name, ncol = 1, scales = "free_y") +
    scale_y_continuous(trans = "log1p", breaks = c(0, 1, 5, 15, 25, 100, 500, 1000, 3000, 10000, 50000)) +
    scale_fill_manual(values = GROUP_COLS, labels = GROUP_LABS, name = NULL) +
    labs(x = NULL, y = NULL, title = ttl) + theme_pub() +
    theme(axis.text.x = element_text(angle = 60, hjust = 1, size = 6), legend.position = "top")
}
save_fig(qc_plot(md, sprintf("QC metrics before filtering (n = %s barcodes)", format(nrow(md), big.mark = ","))),
         "Fig1A_qc_before", 8, 9)
save_fig(qc_plot(md[md$pass, ], sprintf("QC metrics after filtering (n = %s cells)", format(sum(md$pass), big.mark = ","))),
         "Fig1B_qc_after", 8, 9)

# ---- Figure 1C: retention ---------------------------------------------------------
ret <- md %>% mutate(status = case_when(fail_low ~ "Low genes/UMIs", fail_high ~ "High genes/UMIs (MAD)",
                                        fail_mt ~ "High % mito", fail_ribo ~ "High % ribo",
                                        fail_doublet ~ "Doublet", TRUE ~ "Retained")) %>%
  dplyr::count(sample_id, region, group, status) %>%
  mutate(sample_id = factor(sample_id, levels = ord),
         status = factor(status, levels = c("Retained", "Doublet", "High % ribo", "High % mito",
                                            "High genes/UMIs (MAD)", "Low genes/UMIs")))
p1c <- ggplot(ret, aes(sample_id, n, fill = status)) + geom_col(width = 0.8) +
  scale_fill_manual(values = c(Retained = "#2C7BB6", Doublet = "#FDAE61", `High % ribo` = "#ABD9E9",
                               `High % mito` = "#D7191C", `High genes/UMIs (MAD)` = "#984EA3",
                               `Low genes/UMIs` = "grey70"), name = NULL) +
  labs(x = NULL, y = "Barcodes", title = "Cell retention by sample (first failing filter shown)") +
  theme_pub() + theme(axis.text.x = element_text(angle = 60, hjust = 1, size = 6))
save_fig(p1c, "Fig1C_cell_retention", 8, 4)

# ---- Table 1 ------------------------------------------------------------------------
t1 <- md %>% group_by(sample_id) %>% summarise(
  barcodes_cellranger = n(), fail_low = sum(fail_low), fail_high = sum(fail_high & !fail_low),
  fail_mt = sum(fail_mt), fail_ribo = sum(fail_ribo), doublets = sum(fail_doublet),
  cells_retained = sum(pass), pct_retained = round(100 * mean(pass), 1),
  median_genes = median(nFeature_RNA[pass]), median_umis = median(nCount_RNA[pass]),
  median_pct_mt = round(median(percent_mt[pass]), 2), .groups = "drop")
t1 <- merge(ss[, .(gsm, title, sample_id, mouse_id, region, treatment, group, strain, age, instrument, sra)],
            t1, by = "sample_id")
t1 <- t1[order(region, group, mouse_id)]
save_tab(t1, "Table1_sample_summary")

obj <- subset(obj, cells = md$barcode[md$pass])
obj$scDblFinder_score <- md$scDblFinder_score[match(colnames(obj), md$barcode)]
stopifnot(!anyNA(obj$scDblFinder_score))
saveRDS(obj, "data/processed/01_qc_filtered.rds")
log_msg("retained ", ncol(obj), " / ", nrow(md), " barcodes")
