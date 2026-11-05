#!/usr/bin/env Rscript
# =============================================================================
# 07_pcp.R - planar cell polarity (PCP) genes per neuronal subtype:
#   1. baseline expression (Control animals, all analysed subtypes, both regions)
#   2. CORT-induced change (pseudobulk CORT vs Control, primary scope)
#   3. ketamine effect under CORT (CORT_Ket vs CORT)
#   4. correlation with the Synaptic Dysfunction Score
#   PCP Dysregulation Score (PDS) = mean |moderated t| (CORT vs Control) over the
#   core PCP genes that pass expression filtering in that subtype.
#   in : 03_neurons.rds, 04_pb_fits.rds, Table5
#   out: results/tables/Table7_pcp_results.tsv, Table7b_pcp_gene_level.tsv,
#        PCP_gene_ranking.tsv; results/figures/Fig7A-C
# =============================================================================
source("R/utils.R")
suppressPackageStartupMessages({ library(Seurat); library(limma) })
set_seed(7)
dc <- CFG$de; scope <- dc$region_scope
core <- CFG$pcp$core_genes; ext <- CFG$pcp$extended_genes

fits <- readRDS("data/processed/04_pb_fits.rds")
assessable <- names(fits)[!sapply(fits, is.null)]
t5 <- fread("results/tables/Table5_synaptic_dysfunction.tsv")
neu <- readRDS("data/processed/03_neurons.rds")
neu <- subset(neu, subset = subtype_status == "analysed"); neu$subtype <- droplevels(neu$subtype)
core <- intersect(core, rownames(neu)); ext <- intersect(ext, rownames(neu))

# ---- 1. baseline expression ------------------------------------------------------------------
ctrl <- subset(neu, subset = group == "Control")
X <- LayerData(ctrl, "data")[c(core, ext), ]
base <- bind_rows(lapply(levels(ctrl$subtype), function(st) {
  cc <- colnames(ctrl)[ctrl$subtype == st]
  data.frame(subtype = st, gene = rownames(X), mean_expr = Matrix::rowMeans(X[, cc, drop = FALSE]),
             pct_expr = 100 * Matrix::rowMeans(X[, cc, drop = FALSE] > 0), n_cells = length(cc))
}))
base$set <- ifelse(base$gene %in% core, "core", "extended")

# ---- 2/3. CORT and ketamine effects per gene ---------------------------------------------------
eff <- bind_rows(lapply(assessable, function(st) {
  tb <- fits[[st]]$tabs
  g <- c(core, ext)
  get <- function(cn, col) { if (is.null(tb[[cn]])) return(rep(NA, length(g))); tb[[cn]][[col]][match(g, tb[[cn]]$gene)] }
  data.frame(subtype = st, gene = g, set = ifelse(g %in% core, "core", "extended"),
             logFC_cort = get("CORT_vs_Control", "logFC"), t_cort = get("CORT_vs_Control", "t"),
             P_cort = get("CORT_vs_Control", "P.Value"),
             logFC_ket = get("CORTKet_vs_CORT", "logFC"), t_ket = get("CORTKet_vs_CORT", "t"),
             P_ket = get("CORTKet_vs_CORT", "P.Value"),
             logFC_ck_vs_ctrl = get("CORTKet_vs_Control", "logFC"))
}))
eff$tested <- !is.na(eff$logFC_cort)
eff$rescued <- with(eff, tested & !is.na(logFC_ket) & sign(logFC_ket) == -sign(logFC_cort) & abs(logFC_ck_vs_ctrl) < abs(logFC_cort))
eff <- eff %>% left_join(base %>% dplyr::select(subtype, gene, baseline_mean = mean_expr, baseline_pct = pct_expr), by = c("subtype", "gene"))
save_tab(eff %>% mutate(across(where(is.double), ~ signif(.x, 4))), "Table7b_pcp_gene_level")

# ---- PCP module activity (cells in scope, animal level) ----------------------------------------
sneu <- subset(neu, cells = colnames(neu)[neu$subtype %in% assessable & (scope == "pooled" | neu$region == scope)])
sneu$subtype <- droplevels(sneu$subtype)
core_expr <- core[Matrix::rowMeans(LayerData(sneu, "counts")[core, ] > 0) >= 0.02]
sneu <- AddModuleScore(sneu, features = list(core_expr), name = "PCP_", seed = CFG$seed, ctrl = 100, nbin = 24)
sneu$PCP_core <- sneu$PCP_1
md <- sneu@meta.data %>% mutate(subtype = as.character(subtype), mouse_id = as.character(mouse_id))
anim <- md %>% group_by(subtype, mouse_id, group) %>% summarise(n_cells = n(), pcp = mean(PCP_core), .groups = "drop") %>%
  dplyr::filter(n_cells >= dc$min_cells_pseudobulk)
mod <- bind_rows(lapply(assessable, function(st) {
  a <- anim[anim$subtype == st, ]; grp <- factor(a$group, levels = intersect(c("Control", "CORT", "CORT_Ket", "Ket"), unique(a$group)))
  fit <- lm(a$pcp ~ 0 + grp); cf <- coef(fit); names(cf) <- sub("^grp", "", names(cf))
  sd_c <- sd(md$PCP_core[md$subtype == st & md$group == "Control"])
  vc <- vcov(fit); colnames(vc) <- rownames(vc) <- names(cf)
  ct <- function(a1, b1) { d <- cf[a1] - cf[b1]; se <- sqrt(vc[a1, a1] + vc[b1, b1] - 2 * vc[a1, b1]); c(d, 2 * pt(-abs(d / se), df.residual(fit))) }
  c1 <- ct("CORT", "Control"); c2 <- if ("CORT_Ket" %in% names(cf)) ct("CORT_Ket", "CORT") else c(NA, NA)
  data.frame(subtype = st, PCP_module_delta_std = c1[1] / sd_c, PCP_module_P = c1[2],
             PCP_module_ket_delta_std = c2[1] / sd_c, PCP_module_ket_P = c2[2],
             group_mean_Control = cf["Control"], group_mean_CORT = cf["CORT"],
             group_mean_CORT_Ket = cf["CORT_Ket"], group_mean_Ket = cf["Ket"], row.names = NULL)
}))
# cell-level co-variation of PCP module with synaptic composite (Control cells)
ms <- readRDS("data/processed/05_module_scores.rds")
syn_mods <- setdiff(colnames(ms)[-(1:4)], "Immediate_early_genes")
ms$syn <- rowMeans(ms[, syn_mods]); ms$PCP_core <- sneu$PCP_core[match(rownames(ms), colnames(sneu))]
cell_cor <- ms %>% dplyr::filter(group == "Control", !is.na(PCP_core)) %>% mutate(subtype = as.character(subtype)) %>%
  group_by(subtype) %>% summarise(cell_rho_PCP_vs_synaptic = cor(PCP_core, syn, method = "spearman"), .groups = "drop")

# ---- per-subtype summary ------------------------------------------------------------------------------
summ <- eff %>% dplyr::filter(set == "core", tested) %>% group_by(subtype) %>% summarise(
  n_core_tested = n(), PDS = mean(abs(t_cort)), mean_logFC_cort = mean(logFC_cort),
  n_core_down = sum(logFC_cort < 0), n_core_down_p05 = sum(logFC_cort < 0 & P_cort < 0.05),
  n_core_up_p05 = sum(logFC_cort > 0 & P_cort < 0.05),
  PCP_rescue_frac = mean(rescued), mean_logFC_ket = mean(logFC_ket, na.rm = TRUE),
  genes_down_p05 = paste(gene[logFC_cort < 0 & P_cort < 0.05], collapse = ","),
  genes_rescued = paste(gene[rescued], collapse = ","), .groups = "drop") %>%
  left_join(mod, by = "subtype") %>% left_join(cell_cor, by = "subtype") %>%
  left_join(t5[, .(subtype, SDS)], by = "subtype") %>% arrange(desc(PDS))
rho_sub <- cor.test(summ$PCP_module_delta_std, summ$SDS, method = "spearman", exact = FALSE)
summ$rho_PCPdelta_vs_SDS_across_subtypes <- unname(rho_sub$estimate); summ$rho_P <- rho_sub$p.value
save_tab(summ %>% mutate(across(where(is.double), ~ signif(.x, 4))), "Table7_pcp_results")

# gene ranking: consistency of CORT decrease, ketamine reversal, association with SDS
grank <- eff %>% dplyr::filter(tested) %>% left_join(t5[, .(subtype, SDS)], by = "subtype") %>% group_by(gene, set) %>%
  summarise(n_subtypes = n(), n_down = sum(logFC_cort < 0), mean_t_cort = mean(t_cort),
            n_rescued = sum(rescued), mean_t_ket = mean(t_ket, na.rm = TRUE),
            rho_logFC_vs_SDS = if (n() >= 5) cor(logFC_cort, SDS, method = "spearman") else NA_real_,
            baseline_pct_mean = mean(baseline_pct), .groups = "drop") %>%
  mutate(sign_binom_p = mapply(function(k, n) binom.test(k, n, 0.5)$p.value, n_down, n_subtypes),
         importance = (-mean_t_cort) * (n_rescued / n_subtypes)) %>% arrange(desc(importance))
save_tab(grank %>% mutate(across(where(is.double), ~ signif(.x, 3))), "PCP_gene_ranking")

# ---- figures --------------------------------------------------------------------------------------------
st_order <- c(summ$subtype, setdiff(levels(neu$subtype), summ$subtype))
b <- base %>% mutate(subtype = factor(subtype, levels = rev(st_order)), gene = factor(gene, levels = c(core, ext)))
p7a <- ggplot(b, aes(gene, subtype)) + geom_point(aes(size = pct_expr, colour = mean_expr)) +
  geom_vline(xintercept = length(core) + 0.5, linetype = 2, linewidth = 0.3) +
  scale_colour_viridis_c(name = "Mean log-norm\nexpression") + scale_size_continuous(range = c(0.2, 5), name = "% cells") +
  labs(x = NULL, y = NULL, title = "Baseline PCP gene expression (Vehicle + saline animals, PFC + BLA)",
       subtitle = "Core PCP genes left of dashed line; extended pathway genes right") +
  theme_pub(8) + theme(axis.text.x = element_text(angle = 45, hjust = 1, face = "italic"))
save_fig(p7a, "Fig7A_pcp_expression", 9, 5.2)

e2 <- eff %>% dplyr::filter(set == "core") %>% dplyr::select(subtype, gene, `CORT vs Control` = t_cort, `CORT+Ket vs CORT` = t_ket, P_cort, P_ket) %>%
  pivot_longer(c(`CORT vs Control`, `CORT+Ket vs CORT`), names_to = "contrast", values_to = "t") %>%
  mutate(P = ifelse(contrast == "CORT vs Control", P_cort, P_ket), star = ifelse(!is.na(P) & P < 0.05, "*", ""),
         subtype = factor(subtype, levels = rev(summ$subtype)), gene = factor(gene, levels = core))
lim <- max(abs(e2$t), na.rm = TRUE)
p7b1 <- ggplot(e2, aes(gene, subtype, fill = t)) + geom_tile(colour = "white") + geom_text(aes(label = star), size = 3, vjust = 0.75) +
  facet_wrap(~contrast) + scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", limits = c(-lim, lim), na.value = "grey90", name = "moderated t") +
  labs(x = NULL, y = NULL, title = "Core PCP genes: CORT effect and ketamine effect (pseudobulk, grey = not expressed)") +
  theme_pub(8) + theme(axis.text.x = element_text(angle = 45, hjust = 1, face = "italic"), axis.line = element_blank())
ma <- anim %>% mutate(subtype = factor(subtype, levels = summ$subtype), group = factor(group, levels = c("Control", "CORT", "CORT_Ket", "Ket")))
p7b2 <- ggplot(ma, aes(group, pcp, colour = group)) + stat_summary(fun = mean, geom = "crossbar", width = 0.5, linewidth = 0.3, colour = "grey30") +
  geom_point(size = 1.6) + facet_wrap(~subtype, nrow = 1, scales = "free_y") +
  scale_colour_manual(values = GROUP_COLS, labels = GROUP_LABS, name = NULL) +
  labs(x = NULL, y = "PCP core module score", title = "PCP pathway activity per animal") +
  theme_pub(7) + theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), legend.position = "bottom")
save_fig(p7b1 / p7b2 + plot_layout(heights = c(1.3, 1)), "Fig7B_pcp_activity_map", 11, 8)

p7c1 <- ggplot(summ, aes(PCP_module_delta_std, SDS, label = subtype)) + geom_point(size = 2.5, colour = "#542788") +
  geom_smooth(method = "lm", se = FALSE, linewidth = 0.4, colour = "grey50", formula = y ~ x) +
  ggrepel::geom_text_repel(size = 2.3, seed = CFG$seed) + geom_vline(xintercept = 0, linetype = 3) +
  labs(x = "PCP core module change, CORT - Control (SD units)", y = "Synaptic Dysfunction Score",
       title = sprintf("Across subtypes: Spearman rho = %.2f (p = %.2f, n = %d)", rho_sub$estimate, rho_sub$p.value, nrow(summ))) + theme_pub(8)
p7c2 <- ggplot(grank %>% dplyr::filter(set == "core"), aes(reorder(gene, rho_logFC_vs_SDS), rho_logFC_vs_SDS, fill = mean_t_cort)) +
  geom_col() + coord_flip() + scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", name = "mean t\n(CORT)") +
  labs(x = NULL, y = "Spearman rho: gene CORT logFC vs SDS (across subtypes)", title = "Per-gene association") +
  theme_pub(8) + theme(axis.text.y = element_text(face = "italic"))
save_fig(p7c1 + p7c2 + plot_layout(widths = c(1.3, 1)), "Fig7C_pcp_synapse_correlation", 10.5, 4.6)
print(as.data.frame(summ[, c("subtype", "PDS", "mean_logFC_cort", "n_core_down", "PCP_rescue_frac", "PCP_module_delta_std", "SDS", "cell_rho_PCP_vs_synaptic")]))
print(as.data.frame(grank[grank$set == "core", c("gene", "n_subtypes", "n_down", "mean_t_cort", "n_rescued", "rho_logFC_vs_SDS", "baseline_pct_mean")]))
