#!/usr/bin/env Rscript
# =============================================================================
# 03_neurons.R - subset excitatory + inhibitory neurons, re-embed, re-cluster,
# annotate subtypes with cortical / amygdala / striatal markers.
#   in : data/processed/02_atlas.rds, config/markers_neuron.yaml
#   out: data/processed/03_neurons.rds
#        results/tables/Table2b_neuron_subcluster_annotations.tsv,
#        Table3c_neuron_subcluster_markers.tsv, Neuron_counts_by_sample.tsv
#        results/figures/Fig3A_neuron_umap, Fig3B_neuron_subtypes, Fig3C_neuron_counts,
#        FigS3_neuron_marker_dotplot
# =============================================================================
source("R/utils.R")
suppressPackageStartupMessages({ library(Seurat); library(harmony) })
set_seed(3)
nc <- CFG$neurons

atlas <- readRDS("data/processed/02_atlas.rds")
neu <- subset(atlas, subset = celltype %in% c("Excitatory_neurons", "Inhibitory_neurons"))
rm(atlas); gc()
neu <- DietSeurat(neu, layers = c("counts", "data"))
dissoc <- yaml::read_yaml("config/gene_sets.yaml")$dissociation_ieg
neu <- FindVariableFeatures(neu, nfeatures = nc$n_hvg, verbose = FALSE)
hv <- setdiff(VariableFeatures(neu), c(grep("^(mt-|Rp[sl]\\d|Hb[ab]-)", rownames(neu), value = TRUE), dissoc))
VariableFeatures(neu) <- hv
neu <- ScaleData(neu, features = hv, verbose = FALSE)
neu <- RunPCA(neu, features = hv, npcs = 40, seed.use = CFG$seed, verbose = FALSE)
neu <- RunHarmony(neu, group.by.vars = "sample_id", dims.use = 1:nc$n_pcs, verbose = FALSE)
neu <- FindNeighbors(neu, reduction = "harmony", dims = 1:nc$n_pcs, k.param = nc$k_param, verbose = FALSE)
neu <- FindClusters(neu, resolution = nc$resolution, random.seed = CFG$seed, verbose = FALSE)
neu <- RunUMAP(neu, reduction = "harmony", dims = 1:nc$n_pcs, min.dist = 0.3, seed.use = CFG$seed, verbose = FALSE)
neu$subcluster <- factor(paste0("N", neu$seurat_clusters), levels = paste0("N", levels(neu$seurat_clusters)))
Idents(neu) <- "subcluster"

mk <- FindAllMarkers(neu, only.pos = TRUE, logfc.threshold = 0.25, min.pct = 0.1,
                     random.seed = CFG$seed, verbose = FALSE) %>% arrange(cluster, p_val_adj, desc(avg_log2FC))
save_tab(mk, "Table3c_neuron_subcluster_markers")
top <- mk %>% dplyr::filter(p_val_adj < 0.05) %>% group_by(cluster) %>%
  dplyr::slice_max(avg_log2FC, n = 12, with_ties = FALSE) %>% summarise(top_markers = paste(gene, collapse = ", "))

# ---- annotation ----------------------------------------------------------------
mset <- yaml::read_yaml("config/markers_neuron.yaml")
allg <- intersect(unique(c(unlist(mset), "Slc17a7", "Slc17a6", "Gad1", "Gad2")), rownames(neu))
avg <- as.matrix(AverageExpression(neu, features = allg, group.by = "subcluster", layer = "data", verbose = FALSE)$RNA)
lavg <- log1p(avg)
exc_lvl <- colMeans(lavg[intersect(c("Slc17a7", "Slc17a6"), rownames(lavg)), , drop = FALSE])
inh_lvl <- colMeans(lavg[intersect(c("Gad1", "Gad2"), rownames(lavg)), , drop = FALSE])
z <- t(scale(t(lavg))); z[is.na(z)] <- 0
sc_fun <- function(sets) sapply(sets, function(g) colMeans(z[intersect(g, rownames(z)), , drop = FALSE]))
sE <- sc_fun(mset$excitatory); sI <- sc_fun(mset$inhibitory)
ann <- data.frame(subcluster = colnames(avg), exc_level = exc_lvl, inh_level = inh_lvl)
ann$class <- ifelse(ann$exc_level >= ann$inh_level, "Exc", "Inh")
ann$subtype <- sapply(seq_len(nrow(ann)), function(i) {
  s <- if (ann$class[i] == "Exc") sE[i, ] else sI[i, ]; names(s)[which.max(s)] })
ann$score <- sapply(seq_len(nrow(ann)), function(i) max(if (ann$class[i] == "Exc") sE[i, ] else sI[i, ]))
ann$margin <- sapply(seq_len(nrow(ann)), function(i) { s <- sort(if (ann$class[i] == "Exc") sE[i, ] else sI[i, ], TRUE); s[1] - s[2] })
# (i) Low-confidence calls (best-vs-second margin below threshold) are named by
#     their two strongest specific markers instead of forcing a canonical label.
clean_top <- function(cl) {
  sub <- mk[mk$cluster == cl & mk$p_val_adj < 0.05, ]
  g <- sub$gene[order(-sub$avg_log2FC)]
  g <- g[!grepl("^(Gm\\d|AC\\d|AW\\d|BC\\d|mt-|Rp[sl]|.*Rik$|Kcnq1ot1|Malat1|Meg3|Snhg11|Srrm2|Ankrd11)", g)]
  paste(head(g, 2), collapse = "_")
}
low <- ann$margin < nc$min_label_margin
ann$subtype[low] <- paste0(ann$class[low], "_", sapply(ann$subcluster[low], clean_top))
# (ii) Neuron-glia heterotypic doublets / ambient-contaminated subclusters: mean
#     expression of any non-neuronal class marker set has robust z > threshold
#     relative to all neuron subclusters -> excluded.
major <- yaml::read_yaml("config/markers_major.yaml")
glia_sets <- major[c("Astrocytes", "Oligodendrocytes", "OPCs", "Microglia", "Endothelial", "Pericytes", "Ependymal_choroid")]
gav <- log1p(as.matrix(AverageExpression(neu, features = intersect(unique(unlist(glia_sets)), rownames(neu)),
                                          group.by = "subcluster", layer = "data", verbose = FALSE)$RNA))
gsc <- sapply(glia_sets, function(g) colMeans(gav[intersect(g, rownames(gav)), , drop = FALSE]))
grz <- apply(gsc, 2, function(x) (x - median(x)) / (mad(x) + 1e-6))
ann$glia_max_robust_z <- apply(grz, 1, max)[ann$subcluster]
ann$glia_class <- colnames(grz)[apply(grz, 1, which.max)][match(ann$subcluster, rownames(grz))]
ann$subtype[ann$glia_max_robust_z > nc$max_glia_robust_z] <- "Glia_contaminated_excluded"
ov_file <- "config/cluster_overrides.yaml"
if (file.exists(ov_file)) { ov <- yaml::read_yaml(ov_file)$neurons
  for (cl in names(ov)) ann$subtype[ann$subcluster == cl] <- ov[[cl]] }
dom <- neu@meta.data %>% dplyr::count(subcluster, sample_id) %>% group_by(subcluster) %>%
  summarise(top_sample = sample_id[which.max(n)], top_sample_frac = max(n) / sum(n), .groups = "drop")
reg <- neu@meta.data %>% group_by(subcluster) %>% summarise(n_cells = n(), frac_PFC = mean(region == "PFC"), .groups = "drop")
ann <- ann %>% left_join(dom, by = "subcluster") %>% left_join(reg, by = "subcluster") %>% left_join(top, by = c("subcluster" = "cluster"))
ann$subtype[ann$top_sample_frac > CFG$atlas$max_single_sample_frac] <- "Sample_specific_excluded"
neu$subtype <- ann$subtype[match(as.character(neu$subcluster), ann$subcluster)]
save_tab(ann %>% mutate(across(where(is.numeric), ~ round(.x, 3))), "Table2b_neuron_subcluster_annotations")

neu <- subset(neu, subset = !subtype %in% c("Sample_specific_excluded", "Glia_contaminated_excluded"))
st_tab <- table(neu$subtype)
keep <- names(st_tab)[st_tab >= nc$min_cells_per_subtype]
neu$subtype_status <- ifelse(neu$subtype %in% keep, "analysed", "too_few_cells")
st_levels <- c(sort(grep("^Exc", names(st_tab), value = TRUE)), sort(grep("^Inh", names(st_tab), value = TRUE)))
neu$subtype <- factor(neu$subtype, levels = st_levels)

# ---- figures ----------------------------------------------------------------------
um <- cbind(neu@meta.data, Embeddings(neu, "umap")); colnames(um)[(ncol(um) - 1):ncol(um)] <- c("U1", "U2")
um <- um[sample(nrow(um)), ]
ST_COLS <- setNames(colorRampPalette(c(RColorBrewer::brewer.pal(8, "Dark2"), RColorBrewer::brewer.pal(8, "Set1")))(length(st_levels)), st_levels)
lab <- function(v) um %>% group_by(.data[[v]]) %>% summarise(U1 = median(U1), U2 = median(U2))
pu <- function(v, ttl, cols = NULL, labels = TRUE) {
  p <- ggplot(um, aes(U1, U2, colour = .data[[v]])) + geom_point(size = 0.5, alpha = 0.7, shape = 16) +
    coord_equal() + theme_pub() + labs(x = "UMAP 1", y = "UMAP 2", colour = NULL, title = ttl) +
    theme(axis.text = element_blank(), axis.ticks = element_blank()) +
    guides(colour = guide_legend(override.aes = list(size = 2.5, alpha = 1)))
  if (!is.null(cols)) p <- p + scale_colour_manual(values = cols)
  if (labels) p <- p + ggrepel::geom_text_repel(data = lab(v), aes(label = .data[[v]]), colour = "black",
                                                size = 2.5, seed = CFG$seed, max.overlaps = 50)
  p
}
save_fig(pu("subcluster", sprintf("Neurons re-clustered (n = %s)", format(ncol(neu), big.mark = ","))) +
           theme(legend.position = "none"), "Fig3A_neuron_umap", 6, 6)
p3b <- pu("subtype", "Neuronal subtype annotation", ST_COLS) |
  (pu("region", "Region", REGION_COLS, labels = FALSE))
save_fig(p3b + plot_layout(widths = c(1.4, 1)), "Fig3B_neuron_subtypes", 13, 6)

cnt <- neu@meta.data %>% dplyr::count(subtype, region, group, sample_id) %>%
  tidyr::complete(subtype, tidyr::nesting(region, group, sample_id), fill = list(n = 0))
save_tab(cnt, "Neuron_counts_by_sample")
p3c <- ggplot(cnt, aes(group, n, fill = group)) +
  stat_summary(fun = sum, geom = "col", width = 0.75) +
  geom_point(position = position_jitter(width = 0.15, seed = CFG$seed), size = 0.7, shape = 21, fill = "white") +
  facet_grid(region ~ subtype, scales = "free_y") +
  scale_fill_manual(values = GROUP_COLS, labels = GROUP_LABS, name = NULL) +
  geom_hline(yintercept = CFG$de$min_cells_pseudobulk, linetype = 3, linewidth = 0.3) +
  labs(x = NULL, y = "Cells (bar = total; points = per animal)", title = "Neuronal subtype cell counts across conditions") +
  theme_pub(8) + theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
                       strip.text.x = element_text(angle = 90, hjust = 0, size = 6.5), legend.position = "bottom")
save_fig(p3c, "Fig3C_neuron_counts", 13, 5.5)

feat <- lapply(c(mset$excitatory, mset$inhibitory), function(g) intersect(g, rownames(neu))[1:min(3, length(intersect(g, rownames(neu))))])
feat <- unique(c("Slc17a7", "Slc17a6", "Gad1", "Gad2", unlist(feat)))
dp <- DotPlot(neu, features = feat, group.by = "subtype") + theme_pub(7) + labs(x = NULL, y = NULL) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1))
save_fig(dp, "FigS3_neuron_marker_dotplot", 14, 5)

saveRDS(neu, "data/processed/03_neurons.rds")
print(table(neu$subtype, neu$region))
