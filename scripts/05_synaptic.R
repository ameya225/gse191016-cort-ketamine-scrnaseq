#!/usr/bin/env Rscript
# =============================================================================
# 05_synaptic.R - synaptic module scores per neuronal subtype; CORT vs Control
# direction/magnitude; Synaptic Dysfunction Score (SDS).
#   in : data/processed/03_neurons.rds, data/processed/04_pb_fits.rds (assessable set)
#   out: data/processed/05_module_scores.rds
#        results/tables/Table5_synaptic_dysfunction.tsv, Module_effects_long.tsv,
#        Module_gene_sets.tsv
#        results/figures/Fig5A_synaptic_heatmap, Fig5B_module_comparison, Fig5C_sds_ranking
# Statistics: per animal x subtype mean module score (>= min_cells cells), then
# limma on the module x animal matrix with ~0 + group (all four arms), so the
# animal is the unit of replication. Effect size = difference of animal means
# divided by the cell-level SD of that module in Control cells (Cohen's d-like).
# SDS = -mean(standardised CORT effect) over the 10 synaptic modules
#   (positive = CORT lowers synaptic programmes). The IEG module is reported but
#   excluded from SDS because enzymatic dissociation induces IEGs ex vivo.
# =============================================================================
source("R/utils.R"); source("R/genesets.R")
suppressPackageStartupMessages({ library(Seurat); library(limma) })
set_seed(5)
dc <- CFG$de; scope <- dc$region_scope

fits <- readRDS("data/processed/04_pb_fits.rds")
assessable <- names(fits)[!sapply(fits, is.null)]
neu <- readRDS("data/processed/03_neurons.rds")
neu <- subset(neu, cells = colnames(neu)[neu$subtype %in% assessable & (scope == "pooled" | neu$region == scope)])
neu$subtype <- droplevels(neu$subtype)

# ---- module definitions -----------------------------------------------------------------
gs_cfg <- yaml::read_yaml("config/gene_sets.yaml")
expr_frac <- Matrix::rowMeans(LayerData(neu, "counts") > 0)
mean_expr <- Matrix::rowMeans(LayerData(neu, "data"))
expressed <- names(expr_frac)[expr_frac >= 0.05]
cap <- function(g) { g <- intersect(g, expressed); if (length(g) > 200) g <- g[order(-mean_expr[g])][1:200]; g }
modules <- c(lapply(gs_cfg$go_modules, function(id) cap(get_go_term_genes(id))),
             lapply(gs_cfg$curated_modules, function(g) intersect(g, expressed)))
mod_names <- names(modules)
syn_mods <- setdiff(mod_names, "Immediate_early_genes")
save_tab(data.frame(module = rep(mod_names, lengths(modules)), gene = unlist(modules),
                    source = rep(ifelse(mod_names %in% names(gs_cfg$go_modules),
                                        paste0("GO ", unlist(gs_cfg$go_modules)[mod_names]), "curated"), lengths(modules))),
         "Module_gene_sets")
log_msg("module sizes: ", paste(mod_names, lengths(modules), sep = "=", collapse = ", "))

neu <- AddModuleScore(neu, features = modules, name = "MOD_", seed = CFG$seed, ctrl = 100, nbin = 24)
sc_cols <- paste0("MOD_", seq_along(modules)); 
scores <- neu@meta.data[, sc_cols]; colnames(scores) <- mod_names
cellmeta <- neu@meta.data[, c("subtype", "mouse_id", "group", "region")]
saveRDS(cbind(cellmeta, scores), "data/processed/05_module_scores.rds")

# ---- animal-level statistics ---------------------------------------------------------------
df <- cbind(cellmeta, scores) %>% mutate(subtype = as.character(subtype), mouse_id = as.character(mouse_id))
anim <- df %>% group_by(subtype, mouse_id, group) %>% summarise(n_cells = n(), across(all_of(mod_names), mean), .groups = "drop") %>%
  dplyr::filter(n_cells >= dc$min_cells_pseudobulk)
eff <- bind_rows(lapply(assessable, function(st) {
  a <- anim[anim$subtype == st, ]
  grp <- factor(a$group, levels = intersect(c("Control", "CORT", "CORT_Ket", "Ket"), unique(a$group)))
  design <- model.matrix(~ 0 + grp); colnames(design) <- levels(grp)
  M <- t(as.matrix(a[, mod_names])); colnames(M) <- a$mouse_id
  fit <- lmFit(M, design)
  cons <- c(CORT_vs_Control = "CORT-Control", CORTKet_vs_CORT = "CORT_Ket-CORT", Ket_vs_Control = "Ket-Control")
  cons <- cons[sapply(cons, function(x) all(strsplit(x, "-")[[1]] %in% levels(grp)))]
  cm <- makeContrasts(contrasts = cons, levels = design); colnames(cm) <- names(cons)
  f2 <- eBayes(contrasts.fit(fit, cm))
  sd_ctrl <- sapply(mod_names, function(m) sd(df[[m]][df$subtype == st & df$group == "Control"]))
  bind_rows(lapply(names(cons), function(cn) data.frame(subtype = st, contrast = cn, module = mod_names,
    delta = f2$coefficients[, cn], t = f2$t[, cn], P.Value = f2$p.value[, cn],
    delta_std = f2$coefficients[, cn] / sd_ctrl, row.names = NULL)))
}))
save_tab(eff %>% mutate(across(where(is.double), ~ signif(.x, 4))), "Module_effects_long")

cort <- eff %>% dplyr::filter(contrast == "CORT_vs_Control")
sds <- cort %>% group_by(subtype) %>% summarise(
  SDS = -mean(delta_std[module %in% syn_mods]),
  SDS_abs = mean(abs(delta_std[module %in% syn_mods])),
  n_modules_down_p05 = sum(delta < 0 & P.Value < 0.05 & module %in% syn_mods),
  n_modules_up_p05 = sum(delta > 0 & P.Value < 0.05 & module %in% syn_mods),
  n_modules_down = sum(delta < 0 & module %in% syn_mods),
  IEG_delta_std = delta_std[module == "Immediate_early_genes"],
  IEG_P = P.Value[module == "Immediate_early_genes"], .groups = "drop")
# sign-consistency test across the 10 synaptic modules (binomial, H0: P(down) = 0.5).
# Modules overlap, so this is descriptive, not an independent-test p-value.
sds$sign_binom_p <- sapply(sds$n_modules_down, function(k) binom.test(k, length(syn_mods), 0.5)$p.value)
wide <- cort %>% dplyr::select(subtype, module, delta_std) %>% pivot_wider(names_from = module, values_from = delta_std, names_prefix = "dstd_")
ket <- eff %>% dplyr::filter(contrast == "CORTKet_vs_CORT", module %in% syn_mods) %>% group_by(subtype) %>%
  summarise(ket_mean_delta_std = mean(delta_std), .groups = "drop")
sds <- sds %>% left_join(ket, by = "subtype") %>% left_join(wide, by = "subtype") %>%
  arrange(desc(SDS)) %>% mutate(SDS_rank = row_number())
save_tab(sds %>% mutate(across(where(is.double), ~ signif(.x, 4))), "Table5_synaptic_dysfunction")

# ---- figures --------------------------------------------------------------------------------
lv <- rev(sds$subtype)
hm <- cort %>% mutate(subtype = factor(subtype, levels = lv),
                      module = factor(module, levels = mod_names),
                      star = ifelse(P.Value < 0.01, "**", ifelse(P.Value < 0.05, "*", "")))
lim <- max(abs(hm$delta_std))
p5a <- ggplot(hm, aes(module, subtype, fill = delta_std)) + geom_tile(colour = "white", linewidth = 0.4) +
  geom_text(aes(label = star), size = 3, vjust = 0.75) +
  geom_vline(xintercept = length(mod_names) - 0.5, linewidth = 0.6) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", limits = c(-lim, lim),
                       name = "CORT - Control\n(SD units)") +
  labs(x = NULL, y = NULL, title = "Synaptic module change under chronic CORT",
       subtitle = "Animal-level limma; * p<0.05, ** p<0.01 (nominal). IEG module (right) excluded from SDS.") +
  theme_pub(8) + theme(axis.text.x = element_text(angle = 40, hjust = 1), axis.line = element_blank(), axis.ticks = element_blank())
save_fig(p5a, "Fig5A_synaptic_heatmap", 7.5, 4.8)

comp_anim <- anim %>% mutate(synaptic_composite = rowMeans(across(all_of(syn_mods))),
                             subtype = factor(subtype, levels = rev(lv)),
                             group = factor(group, levels = c("Control", "CORT", "CORT_Ket", "Ket")))
p5b <- ggplot(comp_anim, aes(group, synaptic_composite, colour = group)) +
  stat_summary(fun = mean, geom = "crossbar", width = 0.5, linewidth = 0.3, colour = "grey30") +
  geom_point(aes(size = n_cells), alpha = 0.85) +
  facet_wrap(~subtype, nrow = 2, scales = "free_y") +
  scale_colour_manual(values = GROUP_COLS, labels = GROUP_LABS, name = NULL) +
  scale_size_continuous(range = c(1, 3.5), name = "Cells") +
  labs(x = NULL, y = "Mean synaptic module score (10 modules)", title = "Synaptic module score per animal",
       subtitle = sprintf("%s neurons; one point per animal; bar = arm mean", scope)) +
  theme_pub(8) + theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), legend.position = "bottom")
save_fig(p5b, "Fig5B_module_comparison", 9, 5.5)

p5c <- ggplot(sds, aes(SDS, factor(subtype, levels = lv), fill = SDS > 0)) + geom_col(width = 0.7) +
  geom_vline(xintercept = 0, linewidth = 0.3) +
  geom_text(aes(label = sprintf("%d/10 down", n_modules_down), x = ifelse(SDS > 0, SDS, 0)), hjust = -0.1, size = 2.3) +
  scale_fill_manual(values = c(`TRUE` = "#2166AC", `FALSE` = "#B2182B"), guide = "none") +
  scale_x_continuous(expand = expansion(mult = c(0.05, 0.35))) +
  labs(x = "Synaptic Dysfunction Score\n(-mean standardised CORT effect; >0 = synaptic programmes reduced)", y = NULL,
       title = "Neuronal subtypes ranked by synaptic dysfunction") + theme_pub(8)
save_fig(p5c, "Fig5C_sds_ranking", 6.2, 4.2)
print(as.data.frame(sds[, c("subtype", "SDS", "n_modules_down", "n_modules_down_p05", "IEG_delta_std", "ket_mean_delta_std")]))
