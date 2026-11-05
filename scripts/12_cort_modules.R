#!/usr/bin/env Rscript
# =============================================================================
# 12_cort_modules.R - gene-set (module) level CORT effects per PFC population.
#
# Modules
#   CORT read-outs (a priori): GR target genes, circadian clock output genes,
#     clock antiphase genes (config/config.yaml cort_subpop).
#   Synaptic: the 10 synaptic modules + IEG module of the main analysis
#     (results/tables/Module_gene_sets.tsv) and the PSD-95 partner module
#     (PSD-95 complex genes excluding Dlg4 itself).
# Test
#   limma::fry - a self-contained rotation gene-set test on the animal-level voom
#   object from 11 (same models/contrasts). It asks whether the module's genes
#   move together under CORT, with the animal as replicate and gene-gene
#   correlation respected. Reported: fry directional p-value, FDR across
#   populations within module x contrast, and mean logFC of the module genes.
#   in : <outdir>/fits_overall.rds, results/tables/Module_gene_sets.tsv
#   out: <outdir>/tables/T3_module_effects.tsv, T3b_cort_readout_genes.tsv,
#        T4_synaptic_summary.tsv
#        <outdir>/figures/F2A_cort_readouts, F2B_cort_readout_genes,
#        F3A_synaptic_modules, F3B_synaptic_summary
# =============================================================================
source("R/utils.R"); source("R/de_functions.R"); source("R/cort_subpop.R")
suppressPackageStartupMessages(library(limma))
set_seed(12)
cs <- CFG$cort_subpop; OUT <- cs$outdir
save_fig2 <- function(p, name, w, h) { f <- file.path(OUT, "figures", name)
  ggsave(paste0(f, ".png"), plot = p, width = w, height = h, dpi = 300, bg = "white", limitsize = FALSE)
  ggsave(paste0(f, ".svg"), plot = p, width = w, height = h, bg = "white", limitsize = FALSE) }
save_tab2 <- function(df, name) fwrite(as.data.frame(df), file.path(OUT, "tables", paste0(name, ".tsv")), sep = "\t")
CONTR <- c(CORT_vs_Control = "CORT vs Control\n(saline, 2v2)", CORTKet_vs_Ket = "CORT+Ket vs Ket\n(ketamine, 3v3)", CORT_main = "CORT main effect\n(2x2 factorial)")

fits <- readRDS(file.path(OUT, "fits_overall.rds"))
pops <- fread(file.path(OUT, "tables", "T1_populations.tsv")); pops$label <- POP_LABEL(pops$level, pops$population)
lab_order <- pops$label[order(pops$level, -pops$n_cells_pfc)]
ms <- fread("results/tables/Module_gene_sets.tsv")
syn_mods <- setdiff(unique(ms$module), "Immediate_early_genes")
modules <- c(list(GR_targets = cs$gr_targets, Clock_output = cs$clock_output, Clock_antiphase = cs$clock_antiphase),
             split(ms$gene, ms$module)[c(syn_mods, "Immediate_early_genes")],
             list(PSD95_partners = setdiff(cs$psd95_complex, "Dlg4")))
MOD_GROUP <- c(GR_targets = "CORT read-out", Clock_output = "CORT read-out", Clock_antiphase = "CORT read-out",
               setNames(rep("Synaptic", length(syn_mods)), syn_mods), Immediate_early_genes = "Synaptic (IEG)", PSD95_partners = "PSD-95 complex")

fry_one <- function(f, cn, genes) {
  if (cn == "CORT_main") { v <- f$vB; d <- f$designB; con <- which(colnames(d) == "cort") }
  else { v <- f$vA; d <- f$designA; g <- strsplit(c(CORT_vs_Control = "CORT-Control", CORTKet_vs_Ket = "CORT_Ket-Ket")[cn], "-")[[1]]
         con <- setNames(rep(0, ncol(d)), colnames(d)); con[g] <- c(1, -1) }
  idx <- which(rownames(v) %in% genes)
  if (length(idx) < 3) return(NULL)
  r <- fry(v, index = list(set = idx), design = d, contrast = con)
  lfc <- f$tabs[[cn]]$logFC[f$tabs[[cn]]$gene %in% genes]
  data.frame(n_genes = length(idx), direction = r$Direction, p = r$PValue, p_mixed = r$PValue.Mixed,
             mean_logFC = mean(lfc), frac_down = mean(lfc < 0))
}
res <- bind_rows(lapply(names(fits), function(k) bind_rows(lapply(intersect(names(CONTR), names(fits[[k]]$tabs)), function(cn)
  bind_rows(lapply(names(modules), function(m) { r <- fry_one(fits[[k]], cn, modules[[m]])
    if (is.null(r)) NULL else data.frame(key = k, contrast = cn, module = m, module_group = MOD_GROUP[m], r) }))))))
res <- res %>% group_by(module, contrast) %>% mutate(fdr = p.adjust(p, "BH")) %>% ungroup() %>%
  left_join(pops %>% transmute(key = paste(level, population, sep = "::"), label, level), by = "key")
save_tab2(res %>% mutate(across(where(is.double), ~ signif(.x, 4))), "T3_module_effects")

# gene-level CORT read-outs
rg <- unique(c(cs$gr_targets, cs$clock_output, cs$clock_antiphase))
de <- fread(file.path(OUT, "tables", "DE_pseudobulk_all_populations.tsv.gz"))
gl <- de[gene %in% rg & contrast %in% names(CONTR)] %>% left_join(pops %>% transmute(key = paste(level, population, sep = "::"), label, level), by = "key") %>%
  mutate(set = case_when(gene %in% cs$gr_targets & gene %in% cs$clock_output ~ "GR target + clock", gene %in% cs$gr_targets ~ "GR target",
                         gene %in% cs$clock_output ~ "Clock output", TRUE ~ "Clock antiphase"))
save_tab2(gl, "T3b_cort_readout_genes")

# synaptic summary: per population x contrast
syn <- res %>% dplyr::filter(module %in% syn_mods) %>% group_by(key, label, level, contrast) %>%
  summarise(n_modules = n(), synaptic_mean_logFC = mean(mean_logFC), n_modules_down = sum(direction == "Down"),
            n_modules_down_fdr10 = sum(direction == "Down" & fdr < 0.1), n_modules_up_fdr10 = sum(direction == "Up" & fdr < 0.1),
            min_fdr = min(fdr), .groups = "drop")
psd <- res %>% dplyr::filter(module == "PSD95_partners") %>% dplyr::select(key, contrast, psd95_partners_logFC = mean_logFC, psd95_partners_dir = direction, psd95_partners_p = p, psd95_partners_fdr = fdr)
gr  <- res %>% dplyr::filter(module == "GR_targets") %>% dplyr::select(key, contrast, gr_logFC = mean_logFC, gr_dir = direction, gr_p = p, gr_fdr = fdr)
syn <- syn %>% left_join(psd, by = c("key", "contrast")) %>% left_join(gr, by = c("key", "contrast"))
save_tab2(syn %>% mutate(across(where(is.double), ~ signif(.x, 4))), "T4_synaptic_summary")

# ---- figures --------------------------------------------------------------------------------
star <- function(f) ifelse(f < 0.01, "**", ifelse(f < 0.1, "*", ""))
d2 <- res %>% dplyr::filter(module %in% c("GR_targets", "Clock_output", "Clock_antiphase")) %>%
  mutate(label = factor(label, levels = rev(lab_order)), contrast = factor(CONTR[contrast], levels = CONTR),
         module = factor(module, levels = c("GR_targets", "Clock_output", "Clock_antiphase"), labels = c("GR targets", "Clock output\n(Dbp, Nr1d1, Per...)", "Clock antiphase\n(Arntl, Npas2...)")))
lim <- max(abs(d2$mean_logFC))
p2a <- ggplot(d2, aes(module, label, fill = mean_logFC)) + geom_tile(colour = "white") +
  geom_text(aes(label = star(fdr)), size = 3.2, vjust = 0.75) + facet_wrap(~contrast) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", limits = c(-lim, lim), name = "Mean logFC\n(module genes)") +
  labs(x = NULL, y = NULL, title = "Direct CORT read-outs: glucocorticoid-receptor targets and circadian clock genes",
       subtitle = "limma fry on animal-level pseudobulk; * FDR < 0.1, ** FDR < 0.01 (across populations); blank = contrast not estimable") +
  theme_pub(8) + theme(axis.line = element_blank(), axis.ticks = element_blank())
save_fig2(p2a, "F2A_cort_readouts", 11, 0.3 * length(unique(d2$label)) + 2.2)

g2 <- gl %>% dplyr::filter(contrast == "CORT_main", level == "class") %>%
  mutate(gene = factor(gene, levels = rg), label = factor(label, levels = rev(lab_order)), star = ifelse(adj.P.Val < 0.1, "*", ""))
lim <- min(3, max(abs(g2$logFC)))
p2b <- ggplot(g2, aes(gene, label, fill = pmax(pmin(logFC, lim), -lim))) + geom_tile(colour = "white") + geom_text(aes(label = star), size = 3, vjust = 0.75) +
  facet_grid(~set, scales = "free_x", space = "free_x") +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", limits = c(-lim, lim), name = "logFC (capped)") +
  labs(x = NULL, y = NULL, title = "CORT read-out genes, major cell classes (CORT main effect, 2x2 factorial)", subtitle = "* gene FDR < 0.1; grey = not expressed enough to test") +
  theme_pub(8) + theme(axis.text.x = element_text(angle = 60, hjust = 1, face = "italic"), axis.line = element_blank(), strip.text = element_text(size = 7))
save_fig2(p2b, "F2B_cort_readout_genes", 13, 4)

d3 <- res %>% dplyr::filter(module_group %in% c("Synaptic", "Synaptic (IEG)", "PSD-95 complex")) %>%
  mutate(label = factor(label, levels = rev(lab_order)), contrast = factor(CONTR[contrast], levels = CONTR),
         module = factor(module, levels = c(syn_mods, "PSD95_partners", "Immediate_early_genes")))
lim <- max(abs(d3$mean_logFC))
p3a <- ggplot(d3, aes(module, label, fill = mean_logFC)) + geom_tile(colour = "white") + geom_text(aes(label = star(fdr)), size = 3, vjust = 0.75) +
  facet_wrap(~contrast) + scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", limits = c(-lim, lim), name = "Mean logFC") +
  labs(x = NULL, y = NULL, title = "Synaptic modules under CORT, all PFC populations",
       subtitle = "limma fry, animal level; * FDR < 0.1, ** FDR < 0.01 across populations") +
  theme_pub(8) + theme(axis.text.x = element_text(angle = 50, hjust = 1, size = 6.5), axis.line = element_blank(), axis.ticks = element_blank())
save_fig2(p3a, "F3A_synaptic_modules", 14, 0.3 * length(unique(d3$label)) + 2.8)

s3 <- syn %>% mutate(label = factor(label, levels = rev(lab_order)), contrast = factor(CONTR[contrast], levels = CONTR))
p3b <- ggplot(s3, aes(synaptic_mean_logFC, label, colour = level)) + geom_vline(xintercept = 0, linetype = 2, linewidth = 0.3) +
  geom_point(aes(size = n_modules_down)) + facet_wrap(~contrast) +
  scale_colour_manual(values = c(class = "#004585", subtype = "#EB1700"), name = NULL) + scale_size_continuous(range = c(1, 4), name = "Modules down\n(of 10)") +
  labs(x = "Mean logFC across the 10 synaptic modules (< 0 = lower under CORT)", y = NULL, title = "Synaptic programme change per population") + theme_pub(8)
save_fig2(p3b, "F3B_synaptic_summary", 11, 0.3 * length(unique(s3$label)) + 1.8)
print(as.data.frame(res %>% dplyr::filter(module %in% c("GR_targets", "Clock_output", "PSD95_partners"), contrast == "CORT_main") %>%
  dplyr::select(label, module, n_genes, direction, mean_logFC, p, fdr) %>% arrange(module, p)), digits = 3)
