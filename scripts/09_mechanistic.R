#!/usr/bin/env Rscript
# =============================================================================
# 09_mechanistic.R - evidence tables for the top-ranked populations (Table 8):
# dysregulated genes, pathways, synaptic modules, ketamine reversal, PCP genes,
# and candidate biomarkers (CORT-altered, reversed by ketamine, subtype-enriched).
#   out: results/tables/Table9a_top_genes.tsv, Table9b_top_pathways.tsv,
#        Table9c_biomarker_candidates.tsv
# =============================================================================
source("R/utils.R")
n_top <- 3
t8 <- fread("results/tables/Table8_integrated_prioritization.tsv")
top <- head(t8$subtype, n_top)
de <- fread("results/tables/DE_pseudobulk_all.tsv.gz")
cam <- fread("results/tables/CAMERA_GOBP_CORT_vs_Control.tsv.gz")
fg <- fread("results/tables/GSEA_GOBP_CORT_vs_Control.tsv.gz")
mk <- fread("results/tables/Table3c_neuron_subcluster_markers.tsv")
ann <- fread("results/tables/Table2b_neuron_subcluster_annotations.tsv")
gl <- fread("results/tables/Rescue_gene_level.tsv.gz")

w <- dcast(de[subtype %in% top & contrast %in% c("CORT_vs_Control", "CORTKet_vs_CORT", "Ket_vs_Control")],
           subtype + gene ~ contrast, value.var = c("logFC", "P.Value"))
w <- w[!is.na(P.Value_CORT_vs_Control)]
t9a <- w[order(P.Value_CORT_vs_Control), head(.SD, 25), by = subtype]
t9a[, ketamine_reverses := sign(logFC_CORTKet_vs_CORT) == -sign(logFC_CORT_vs_Control)]
save_tab(t9a[, lapply(.SD, function(x) if (is.double(x)) signif(x, 3) else x)], "Table9a_top_genes")

t9b <- rbind(
  cam[subtype %in% top][order(PValue), head(.SD, 10), by = subtype][, .(subtype, method = "camera", term, direction = Direction, p = PValue, fdr = FDR, NES = NA_real_, n_genes = NGenes, leading_edge = NA_character_)],
  fg[subtype %in% top][order(pval), head(.SD, 10), by = subtype][, .(subtype, method = "fgsea", term, direction = ifelse(NES > 0, "Up", "Down"), p = pval, fdr = padj, NES, n_genes = size, leading_edge = substr(leadingEdge, 1, 120))])
save_tab(t9b[, lapply(.SD, function(x) if (is.double(x)) signif(x, 3) else x)], "Table9b_top_pathways")

# biomarker candidates: nominal CORT change, opposite ketamine change, and enriched in the
# subtype's subclusters (marker avg_log2FC > 0.5)
sub2st <- setNames(ann$subtype, ann$subcluster)
mk[, subtype := sub2st[cluster]]
spec <- mk[p_val_adj < 0.05 & avg_log2FC > 0.5, .(marker_log2FC = max(avg_log2FC)), by = .(subtype, gene)]
bm <- merge(w, spec, by = c("subtype", "gene"))
bm <- bm[P.Value_CORT_vs_Control < 0.05 & sign(logFC_CORTKet_vs_CORT) == -sign(logFC_CORT_vs_Control)]
bm <- bm[order(subtype, P.Value_CORT_vs_Control)]
save_tab(bm[, lapply(.SD, function(x) if (is.double(x)) signif(x, 3) else x)], "Table9c_biomarker_candidates")
print(t9a[, head(.SD, 8), by = subtype][, .(subtype, gene, lfc = round(logFC_CORT_vs_Control, 2), p = signif(P.Value_CORT_vs_Control, 2), ket = round(logFC_CORTKet_vs_CORT, 2))])
print(bm[, .(subtype, gene, lfc = round(logFC_CORT_vs_Control, 2), ket = round(logFC_CORTKet_vs_CORT, 2), marker_log2FC = round(marker_log2FC, 2))])
print(t9b[, .(subtype, method, term = substr(term, 1, 55), direction, p = signif(p, 2), fdr = signif(fdr, 2))])
