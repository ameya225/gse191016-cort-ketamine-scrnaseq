#!/usr/bin/env Rscript
# =============================================================================
# 13_psd95.R - PSD-95 (Dlg4) expression and CORT dysregulation across PFC
# populations (all major classes + neuronal subtypes).
#   1. Baseline: % of cells detecting Dlg4 and mean log-normalised expression in
#      vehicle+saline animals; pseudobulk Dlg4 CPM for every animal.
#   2. CORT effect on Dlg4: limma statistics from the animal-level models of
#      script 11 for the three CORT contrasts (logFC with approximate 95% CI =
#      logFC +/- 1.96 * logFC / t).
#   3. Detection-rate check: fraction of Dlg4+ cells per animal, with the
#      animal's median UMI count shown, because detection scales with depth.
#   4. MAGUK family (Dlg1-4) and PSD-95 complex genes per population.
#   5. Does Dlg4 change track the synaptic-module change across populations?
#   in : <outdir>/pfc_populations.rds, fits_overall.rds, tables from 11/12
#   out: <outdir>/tables/T5_dlg4_baseline.tsv, T6_dlg4_cort.tsv, T6b_dlg4_per_animal.tsv,
#        T7_psd95_complex_genes.tsv
#        <outdir>/figures/F4A_dlg4_baseline, F4B_dlg4_per_animal, F4C_dlg4_forest,
#        F4D_psd95_complex_genes, F4E_dlg4_vs_synaptic
# =============================================================================
source("R/utils.R"); source("R/de_functions.R"); source("R/cort_subpop.R")
suppressPackageStartupMessages({ library(Seurat); library(edgeR) })
set_seed(13)
cs <- CFG$cort_subpop; OUT <- cs$outdir
save_fig2 <- function(p, name, w, h) { f <- file.path(OUT, "figures", name)
  ggsave(paste0(f, ".png"), plot = p, width = w, height = h, dpi = 300, bg = "white", limitsize = FALSE)
  ggsave(paste0(f, ".svg"), plot = p, width = w, height = h, bg = "white", limitsize = FALSE) }
save_tab2 <- function(df, name) fwrite(as.data.frame(df), file.path(OUT, "tables", paste0(name, ".tsv")), sep = "\t")
CONTR <- c(CORT_vs_Control = "CORT vs Control (saline, 2v2)", CORTKet_vs_Ket = "CORT+Ket vs Ket (ketamine, 3v3)", CORT_main = "CORT main effect (2x2 factorial)")

obj <- readRDS(file.path(OUT, "pfc_populations.rds"))
pops <- fread(file.path(OUT, "tables", "T1_populations.tsv")); pops$label <- POP_LABEL(pops$level, pops$population)
pops$key <- paste(pops$level, pops$population, sep = "::")
lab_order <- pops$label[order(pops$level, -pops$n_cells_pfc)]
de <- fread(file.path(OUT, "tables", "DE_pseudobulk_all_populations.tsv.gz"))
syn <- fread(file.path(OUT, "tables", "T4_synaptic_summary.tsv"))
G <- "Dlg4"; stopifnot(G %in% rownames(obj))
X <- LayerData(obj, "data"); C <- LayerData(obj, "counts")

# ---- 1. baseline + per-animal ------------------------------------------------------------------
per_animal <- bind_rows(lapply(seq_len(nrow(pops)), function(i) {
  cells <- pop_cells(obj, pops$level[i], pops$population[i]); md <- obj@meta.data[cells, ]
  bind_rows(lapply(split(cells, as.character(md$mouse_id)), function(cc) {
    cnt <- C[, cc, drop = FALSE]; lib <- sum(cnt)
    data.frame(key = pops$key[i], label = pops$label[i], mouse_id = as.character(obj$mouse_id[cc[1]]), group = obj$group[cc[1]],
               n_cells = length(cc), dlg4_cpm = 1e6 * sum(cnt[G, ]) / lib, dlg4_detect = mean(C[G, cc] > 0),
               dlg4_mean_lognorm = mean(X[G, cc]), median_umi = median(obj$nCount_RNA[cc]))
  }))
}))
save_tab2(per_animal %>% mutate(across(where(is.double), ~ signif(.x, 4))), "T6b_dlg4_per_animal")
base <- per_animal %>% dplyr::filter(group == "Control") %>% group_by(key, label) %>%
  summarise(n_cells_vehicle_saline = sum(n_cells), pct_cells_dlg4 = 100 * weighted.mean(dlg4_detect, n_cells),
            mean_lognorm = weighted.mean(dlg4_mean_lognorm, n_cells), cpm_mean = mean(dlg4_cpm), .groups = "drop") %>%
  left_join(per_animal %>% group_by(key) %>% summarise(pct_cells_dlg4_all_animals = 100 * weighted.mean(dlg4_detect, n_cells),
                                                       cpm_all_animals = mean(dlg4_cpm), .groups = "drop"), by = "key") %>%
  arrange(desc(cpm_all_animals))
save_tab2(base %>% mutate(across(where(is.double), ~ signif(.x, 4))), "T5_dlg4_baseline")

# ---- 2. CORT effect on Dlg4 --------------------------------------------------------------------
d4 <- de[gene == G & contrast %in% names(CONTR)] %>% left_join(pops[, c("key", "label", "level")], by = "key") %>%
  mutate(se = abs(logFC / t), lo = logFC - 1.96 * se, hi = logFC + 1.96 * se)
untested <- pops %>% tidyr::crossing(contrast = names(CONTR)) %>% anti_join(d4, by = c("key", "contrast"))
fits <- readRDS(file.path(OUT, "fits_overall.rds"))
untested$reason <- mapply(function(k, cn) if (is.null(fits[[k]]$tabs[[cn]])) "contrast not estimable" else "Dlg4 below expression filter", untested$key, untested$contrast)
t6 <- bind_rows(d4 %>% mutate(reason = "tested"), untested %>% dplyr::select(key, label, level, contrast, reason))
t6 <- t6 %>% left_join(syn %>% dplyr::select(key, contrast, synaptic_mean_logFC, n_modules_down, psd95_partners_logFC, psd95_partners_p), by = c("key", "contrast"))
save_tab2(t6 %>% mutate(across(where(is.double), ~ signif(.x, 4))), "T6_dlg4_cort")

# ---- 4. complex genes ---------------------------------------------------------------------------
cg <- de[gene %in% c(cs$psd95_complex, cs$maguk_family) & contrast %in% names(CONTR)] %>% left_join(pops[, c("key", "label", "level")], by = "key")
save_tab2(cg %>% mutate(across(where(is.double), ~ signif(.x, 4))), "T7_psd95_complex_genes")

# ---- figures --------------------------------------------------------------------------------------
b4 <- base %>% mutate(label = factor(label, levels = rev(base$label)))
p4a <- ggplot(b4, aes(cpm_all_animals, label)) + geom_col(fill = "grey75", width = 0.7) +
  geom_point(aes(x = cpm_all_animals, size = pct_cells_dlg4_all_animals), colour = "#EB1700") +
  scale_size_continuous(range = c(1, 5), name = "% cells with\nDlg4 detected") +
  labs(x = "Dlg4 pseudobulk CPM (mean over animals)", y = NULL, title = "Baseline PSD-95 (Dlg4) expression across PFC populations",
       subtitle = "PSD-95 is a neuronal postsynaptic scaffold; glial/vascular signal is low and partly ambient") + theme_pub(8)
save_fig2(p4a, "F4A_dlg4_baseline", 7.5, 0.28 * nrow(b4) + 1.5)

pa <- per_animal %>% dplyr::filter(n_cells >= CFG$de$min_cells_pseudobulk) %>%
  mutate(label = factor(label, levels = lab_order), group = factor(group, levels = c("Control", "CORT", "CORT_Ket", "Ket")))
p4b <- ggplot(pa, aes(group, dlg4_cpm, colour = group)) + stat_summary(fun = mean, geom = "crossbar", width = 0.5, linewidth = 0.3, colour = "grey30") +
  geom_point(aes(size = n_cells), alpha = 0.85) + facet_wrap(~label, scales = "free_y", ncol = 6) +
  scale_colour_manual(values = GROUP_COLS, labels = GROUP_LABS, name = NULL) + scale_size_continuous(range = c(0.8, 3), name = "Cells") +
  labs(x = NULL, y = "Dlg4 CPM (pseudobulk per animal)", title = "Dlg4 per animal, every PFC population (animals with >= 5 cells)") +
  theme_pub(7) + theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), legend.position = "bottom")
save_fig2(p4b, "F4B_dlg4_per_animal", 12, 1.7 * ceiling(length(unique(pa$label)) / 6) + 1.2)

f4 <- d4 %>% mutate(label = factor(label, levels = rev(lab_order)), contrast = factor(CONTR[contrast], levels = CONTR), sig = adj.P.Val < 0.1)
p4c <- ggplot(f4, aes(logFC, label, colour = level)) + geom_vline(xintercept = 0, linetype = 2, linewidth = 0.3) +
  geom_errorbar(aes(xmin = lo, xmax = hi), width = 0.25, orientation = "y") + geom_point(aes(shape = sig), size = 2.3) +
  facet_wrap(~contrast) + scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 8), name = "FDR < 0.1") +
  scale_colour_manual(values = c(class = "#004585", subtype = "#EB1700"), name = NULL) +
  labs(x = "Dlg4 logFC under CORT (approx. 95% CI)", y = NULL, title = "PSD-95 (Dlg4) change under CORT per population",
       subtitle = "Animal-level limma-voom; populations missing from a panel: contrast not estimable or Dlg4 not expressed enough") + theme_pub(8)
save_fig2(p4c, "F4C_dlg4_forest", 11, 0.3 * length(unique(f4$label)) + 1.8)

cgn <- cg %>% dplyr::filter(contrast %in% c("CORT_vs_Control", "CORT_main"), grepl("^(Exc|Inh)|neurons", label)) %>%
  mutate(gene = factor(gene, levels = unique(c(cs$maguk_family, cs$psd95_complex))), label = factor(label, levels = rev(lab_order)),
         contrast = factor(CONTR[contrast], levels = CONTR), star = ifelse(P.Value < 0.01, "+", ""))
lim <- min(1.5, max(abs(cgn$logFC)))
p4d <- ggplot(cgn, aes(gene, label, fill = pmax(pmin(logFC, lim), -lim))) + geom_tile(colour = "white") + geom_text(aes(label = star), size = 2.6) +
  facet_wrap(~contrast, ncol = 1) + scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", limits = c(-lim, lim), name = "logFC (capped)") +
  labs(x = NULL, y = NULL, title = "MAGUK family and PSD-95 complex genes in neuronal populations",
       subtitle = "+ nominal p < 0.01 (no gene reaches FDR < 0.1); grey = not tested") +
  theme_pub(7) + theme(axis.text.x = element_text(angle = 60, hjust = 1, face = "italic"), axis.line = element_blank())
save_fig2(p4d, "F4D_psd95_complex_genes", 12, 7)

sc <- d4 %>% left_join(syn %>% dplyr::select(key, contrast, synaptic_mean_logFC), by = c("key", "contrast")) %>%
  mutate(contrast = factor(CONTR[contrast], levels = CONTR))
rho <- sc %>% group_by(contrast) %>% summarise(rho = cor(logFC, synaptic_mean_logFC, method = "spearman", use = "complete.obs"), n = sum(!is.na(synaptic_mean_logFC)), .groups = "drop")
p4e <- ggplot(sc, aes(synaptic_mean_logFC, logFC, colour = level, label = sub("^\\[class\\] ", "", label))) +
  geom_hline(yintercept = 0, linetype = 3) + geom_vline(xintercept = 0, linetype = 3) + geom_point(size = 2) +
  ggrepel::geom_text_repel(size = 2, seed = CFG$seed, show.legend = FALSE, max.overlaps = 30) + facet_wrap(~contrast) +
  geom_text(data = rho, aes(x = -Inf, y = Inf, label = sprintf("Spearman rho = %.2f (n = %d)", rho, n)), inherit.aes = FALSE, hjust = -0.05, vjust = 1.3, size = 2.6) +
  scale_colour_manual(values = c(class = "#004585", subtype = "#EB1700"), name = NULL) +
  labs(x = "Mean logFC across 10 synaptic modules", y = "Dlg4 logFC", title = "Does PSD-95 change track the synaptic programme change?") + theme_pub(8)
save_fig2(p4e, "F4E_dlg4_vs_synaptic", 12, 4.5)
print(as.data.frame(t6 %>% dplyr::filter(reason == "tested") %>% dplyr::select(label, contrast, logFC, P.Value, adj.P.Val, AveExpr) %>% arrange(contrast, P.Value)), digits = 3)
print(as.data.frame(base[, c("label", "pct_cells_dlg4", "cpm_all_animals", "pct_cells_dlg4_all_animals")]), digits = 3); print(rho)
