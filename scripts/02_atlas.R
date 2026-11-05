#!/usr/bin/env Rscript
# =============================================================================
# 02_atlas.R - normalisation, HVGs, PCA, Harmony (by library), kNN graph,
# Louvain clustering, UMAP, marker genes and canonical-marker annotation.
#   in : data/processed/01_qc_filtered.rds, config/markers_major.yaml
#   out: data/processed/02_atlas.rds
#        results/tables/Table2_cluster_annotations.tsv, Table3_marker_genes.tsv,
#        Table3b_marker_gene_top10.tsv, Atlas_marker_score_matrix.tsv
#        results/figures/Fig2A-D, FigS2_marker_dotplot
# =============================================================================
source("R/utils.R")
suppressPackageStartupMessages({ library(Seurat); library(harmony) })
set_seed(2)
a <- CFG$atlas

obj <- readRDS("data/processed/01_qc_filtered.rds")
obj <- NormalizeData(obj, normalization.method = "LogNormalize", scale.factor = 1e4, verbose = FALSE)
obj <- FindVariableFeatures(obj, selection.method = "vst", nfeatures = a$n_hvg, verbose = FALSE)
# exclude mito / ribo / IEG-dissociation genes from HVGs so they do not drive the embedding
dissoc <- yaml::read_yaml("config/gene_sets.yaml")$dissociation_ieg
hv <- setdiff(VariableFeatures(obj), c(grep("^(mt-|Rp[sl]\\d)", rownames(obj), value = TRUE), dissoc))
VariableFeatures(obj) <- hv
obj <- ScaleData(obj, features = hv, verbose = FALSE)
obj <- RunPCA(obj, features = hv, npcs = 50, seed.use = CFG$seed, verbose = FALSE)
obj <- RunHarmony(obj, group.by.vars = a$harmony_group, dims.use = 1:a$n_pcs, verbose = FALSE)
obj <- FindNeighbors(obj, reduction = "harmony", dims = 1:a$n_pcs, k.param = a$k_param, verbose = FALSE)
obj <- FindClusters(obj, resolution = a$resolution, random.seed = CFG$seed, verbose = FALSE)
obj <- RunUMAP(obj, reduction = "harmony", dims = 1:a$n_pcs, min.dist = a$umap_min_dist,
               seed.use = CFG$seed, verbose = FALSE)
obj$cluster <- factor(paste0("C", obj$seurat_clusters), levels = paste0("C", levels(obj$seurat_clusters)))
Idents(obj) <- "cluster"
log_msg(nlevels(obj$cluster), " clusters")

# ---- markers (Wilcoxon via presto backend) ------------------------------------------
mk <- FindAllMarkers(obj, only.pos = TRUE, logfc.threshold = 0.25, min.pct = 0.1,
                     max.cells.per.ident = 2000, random.seed = CFG$seed, verbose = FALSE)
mk <- mk %>% arrange(cluster, p_val_adj, desc(avg_log2FC))
save_tab(mk, "Table3_marker_genes")
top10 <- mk %>% dplyr::filter(p_val_adj < 0.05) %>% group_by(cluster) %>% dplyr::slice_max(avg_log2FC, n = 10, with_ties = FALSE)
save_tab(top10, "Table3b_marker_gene_top10")

# ---- canonical-marker annotation ----------------------------------------------------
# Score = mean over marker genes of the z-scored (across clusters) cluster-mean
# log-expression. Cluster -> class with the highest score. Manual overrides (if
# any) live in config/cluster_overrides.yaml so they are versioned, not ad hoc.
markers <- yaml::read_yaml("config/markers_major.yaml")
avg <- as.matrix(AverageExpression(obj, features = intersect(unique(unlist(markers)), rownames(obj)),
                                   group.by = "cluster", layer = "data", verbose = FALSE)$RNA)
stopifnot(all(colnames(avg) %in% levels(obj$cluster)))
z <- t(scale(t(log1p(avg)))); z[is.na(z)] <- 0
score <- sapply(markers, function(g) colMeans(z[intersect(g, rownames(z)), , drop = FALSE]))
best <- apply(score, 1, function(s) names(s)[which.max(s)])
second <- apply(score, 1, function(s) sort(s, decreasing = TRUE)[2])
ann <- data.frame(cluster = rownames(score), celltype = best, score_best = apply(score, 1, max),
                  margin = apply(score, 1, max) - second)
ov_file <- "config/cluster_overrides.yaml"
if (file.exists(ov_file)) {
  ov <- yaml::read_yaml(ov_file)$atlas
  for (cl in names(ov)) ann$celltype[ann$cluster == cl] <- ov[[cl]]
}
# Library-specific clusters: > max_single_sample_frac of cells from one library are
# technical (one animal/library), not a cell type -> excluded from all downstream analyses.
dom <- obj@meta.data %>% dplyr::count(cluster, sample_id) %>% group_by(cluster) %>%
  summarise(top_sample = sample_id[which.max(n)], top_sample_frac = max(n) / sum(n), .groups = "drop")
ann <- left_join(ann, dom, by = "cluster")
ann$celltype[ann$top_sample_frac > a$max_single_sample_frac] <- "Sample_specific_excluded"
obj$celltype <- ann$celltype[match(as.character(obj$cluster), ann$cluster)]
save_tab(cbind(cluster = rownames(score), round(score, 3)), "Atlas_marker_score_matrix")

comp <- obj@meta.data %>% dplyr::count(cluster, region) %>% pivot_wider(names_from = region, values_from = n, values_fill = 0)
grp  <- obj@meta.data %>% dplyr::count(cluster, group) %>% pivot_wider(names_from = group, values_from = n, values_fill = 0, names_prefix = "n_")
t2 <- ann %>% left_join(comp, by = "cluster") %>% left_join(grp, by = "cluster") %>%
  mutate(n_cells = PFC + BLA, n_samples = as.vector(tapply(obj$sample_id, obj$cluster, function(x) length(unique(x)))[cluster])) %>%
  left_join(top10 %>% group_by(cluster) %>% summarise(top_markers = paste(gene, collapse = ", ")), by = "cluster")
t2$score_best <- round(t2$score_best, 3); t2$top_sample_frac <- round(t2$top_sample_frac, 3); t2$margin <- round(t2$margin, 3)
save_tab(t2, "Table2_cluster_annotations")

# ---- figures --------------------------------------------------------------------
um <- cbind(obj@meta.data, Embeddings(obj, "umap"))
names(um)[names(um) %in% c("umap_1", "UMAP_1")] <- "U1"; names(um)[names(um) %in% c("umap_2", "UMAP_2")] <- "U2"
um <- um[sample(nrow(um)), ]
lab_pos <- function(v) um %>% group_by(.data[[v]]) %>% summarise(U1 = median(U1), U2 = median(U2))
base_umap <- function(v, cols = NULL, lab = TRUE, ttl = v, legend = "right") {
  p <- ggplot(um, aes(U1, U2, colour = .data[[v]])) + geom_point(size = 0.35, alpha = 0.7, shape = 16) +
    labs(x = "UMAP 1", y = "UMAP 2", title = ttl, colour = NULL) + theme_pub() + coord_equal() +
    theme(axis.text = element_blank(), axis.ticks = element_blank(), legend.position = legend) +
    guides(colour = guide_legend(override.aes = list(size = 2, alpha = 1)))
  if (!is.null(cols)) p <- p + scale_colour_manual(values = cols)
  if (lab) p <- p + ggrepel::geom_text_repel(data = lab_pos(v), aes(label = .data[[v]]), colour = "black",
                                             size = 2.6, max.overlaps = 50, seed = CFG$seed)
  p
}
ct_levels <- c(names(markers), "Sample_specific_excluded")
CT_COLS <- setNames(c(RColorBrewer::brewer.pal(8, "Dark2"), RColorBrewer::brewer.pal(12, "Paired"))[seq_along(ct_levels)], ct_levels)
obj$celltype <- factor(obj$celltype, levels = intersect(ct_levels, unique(obj$celltype)))
um$celltype <- factor(um$celltype, levels = levels(obj$celltype))
save_fig(base_umap("cluster", ttl = sprintf("Clusters (n = %s cells)", format(ncol(obj), big.mark = ",")), legend = "none"), "Fig2A_umap_cluster", 6, 6)
save_fig(base_umap("celltype", cols = CT_COLS, ttl = "Major cell classes"), "Fig2B_umap_celltype", 7.5, 6)
save_fig(base_umap("group", cols = GROUP_COLS, lab = FALSE, ttl = "Treatment group") +
           scale_colour_manual(values = GROUP_COLS, labels = GROUP_LABS, name = NULL), "Fig2C_umap_treatment", 7.5, 6)
save_fig(base_umap("region", cols = REGION_COLS, lab = FALSE, ttl = "Brain region"), "Fig2D_umap_region", 7, 6)

dp <- DotPlot(obj, features = lapply(markers, function(g) intersect(g, rownames(obj))), group.by = "cluster") +
  theme_pub(7) + theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, size = 5.5),
                       strip.text.x = element_text(angle = 90, size = 6)) + labs(x = NULL, y = NULL)
save_fig(dp, "FigS2_marker_dotplot", 16, 9)

saveRDS(obj, "data/processed/02_atlas.rds")
print(table(obj$celltype, obj$region))
