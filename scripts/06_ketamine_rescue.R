#!/usr/bin/env Rscript
# =============================================================================
# 06_ketamine_rescue.R - does ketamine (CORT+Ket) move CORT-altered genes back
# toward Control?
#   CORT genes : pseudobulk CORT vs Control p < 0.05 and |logFC| >= 0.25
#                (top 100 by p if fewer than 20 pass)
#   per gene   : d_cort = CORT - Control, d_ck = CORT_Ket - Control (logFC)
#                normalised toward control  <=>  |d_ck| < |d_cort|
#   Rescue fraction = share of CORT genes normalised toward control.
# Selection bias: genes are selected on a noisy CORT-vs-Control difference, so
# an independent arm (CORT_Ket) is expected to look "closer to control" by
# regression to the mean alone. The null is obtained by permuting the CORT /
# CORT_Ket labels among the 5 CORT-exposed animals (choose(5,2) = 10 labellings,
# 9 non-observed) and repeating selection + scoring.
#   Rescue Score = observed rescue fraction - mean permutation rescue fraction.
#   in : data/processed/04_pseudobulk.rds, 04_pb_fits.rds, 04 & 05 tables
#   out: results/tables/Table6_ketamine_rescue.tsv, Rescue_gene_level.tsv.gz,
#        Rescue_permutations.tsv; results/figures/Fig6A-C
# =============================================================================
source("R/utils.R"); source("R/de_functions.R")
set_seed(6)
rc <- CFG$rescue

pb <- readRDS("data/processed/04_pseudobulk.rds")
fits <- readRDS("data/processed/04_pb_fits.rds")
assessable <- names(fits)[!sapply(fits, is.null)]
t4 <- fread("results/tables/Table4_cort_vulnerability.tsv")
t5 <- fread("results/tables/Table5_synaptic_dysfunction.tsv")
mod_eff <- fread("results/tables/Module_effects_long.tsv")

select_cort_genes <- function(tt) {
  g <- tt$gene[tt$P.Value < rc$cort_gene_p & abs(tt$logFC) >= rc$cort_gene_min_lfc]
  if (length(g) < rc$min_cort_genes) g <- tt$gene[order(tt$P.Value)][1:min(rc$top_n_fallback, nrow(tt))]
  g
}
rescue_stats <- function(f) {
  a <- f$tabs$CORT_vs_Control; b <- f$tabs$CORTKet_vs_Control
  if (is.null(b)) return(NULL)
  g <- select_cort_genes(a)
  d_cort <- a$logFC[match(g, a$gene)]; d_ck <- b$logFC[match(g, b$gene)]
  r <- d_ck / d_cort
  list(genes = data.frame(gene = g, d_cort = d_cort, d_ck = d_ck, ratio = r,
                          P_cort = a$P.Value[match(g, a$gene)],
                          P_ket_vs_cort = f$tabs$CORTKet_vs_CORT$P.Value[match(g, f$tabs$CORTKet_vs_CORT$gene)]),
       frac = mean(abs(d_ck) < abs(d_cort)),
       median_recovery = median(pmin(pmax(1 - r, -1), 2)),     # 1 = full recovery, 0 = none
       n_genes = length(g))
}

obs <- lapply(setNames(assessable, assessable), function(st) rescue_stats(fits[[st]]))

# ---- permutation null ------------------------------------------------------------------
cort_exposed <- sort(unique(pb$meta$mouse_id[pb$meta$group %in% c("CORT", "CORT_Ket")]))
true_cort <- sort(unique(pb$meta$mouse_id[pb$meta$group == "CORT"]))
labellings <- combn(cort_exposed, length(true_cort), simplify = FALSE)
labellings <- labellings[!sapply(labellings, function(x) identical(sort(x), true_cort))]
base_map <- unique(pb$meta[, c("mouse_id", "group")]); base_map <- setNames(base_map$group, base_map$mouse_id)
perm <- bind_rows(lapply(seq_along(labellings), function(i) {
  gm <- base_map; gm[cort_exposed] <- ifelse(cort_exposed %in% labellings[[i]], "CORT", "CORT_Ket")
  bind_rows(lapply(assessable, function(st) {
    f <- fit_pseudobulk(pb$counts, pb$meta[pb$meta$subtype == st, ], group_override = gm)
    if (is.null(f)) return(NULL)
    s <- rescue_stats(f); if (is.null(s)) return(NULL)
    data.frame(perm = i, cort_animals = paste(labellings[[i]], collapse = "+"), subtype = st,
               frac = s$frac, median_recovery = s$median_recovery)
  }))
}))
save_tab(perm, "Rescue_permutations")

# ---- per-subtype table -------------------------------------------------------------------
syn_mods <- setdiff(unique(mod_eff$module), "Immediate_early_genes")
mod_rescue <- mod_eff[module %in% syn_mods & contrast %in% c("CORT_vs_Control", "CORTKet_vs_CORT")] %>%
  dplyr::select(subtype, module, contrast, delta) %>% pivot_wider(names_from = contrast, values_from = delta) %>%
  group_by(subtype) %>% summarise(module_rescue_frac = mean(sign(CORTKet_vs_CORT) == -sign(CORT_vs_Control)), .groups = "drop")
t6 <- bind_rows(lapply(assessable, function(st) {
  o <- obs[[st]]; p <- perm[perm$subtype == st, ]
  data.frame(subtype = st, n_cort_genes = o$n_genes,
             n_animals_cortket = fits[[st]]$n_per_group$CORT_Ket,
             rescue_fraction = o$frac, null_mean = mean(p$frac), null_min = min(p$frac), null_max = max(p$frac),
             rescue_perm_p = (1 + sum(p$frac >= o$frac)) / (1 + nrow(p)),
             median_recovery = o$median_recovery, null_median_recovery = mean(p$median_recovery),
             n_genes_ket_vs_cort_p05 = sum(o$genes$P_ket_vs_cort < 0.05 & sign(o$genes$d_ck - o$genes$d_cort) == -sign(o$genes$d_cort), na.rm = TRUE))
})) %>% mutate(Rescue_Score = rescue_fraction - null_mean) %>%
  left_join(mod_rescue, by = "subtype") %>%
  arrange(desc(Rescue_Score)) %>% mutate(Rescue_rank = row_number())
save_tab(t6 %>% mutate(across(where(is.double), ~ signif(.x, 4))), "Table6_ketamine_rescue")
gl <- bind_rows(lapply(assessable, function(st) data.frame(subtype = st, obs[[st]]$genes)))
gl$category <- cut(gl$ratio, c(-Inf, 0, 0.5, 1, Inf), labels = c("Complete / overshoot (r<=0)", "Strong (0<r<=0.5)", "Partial (0.5<r<1)", "Not rescued / worse (r>=1)"))
fwrite(gl, "results/tables/Rescue_gene_level.tsv.gz", sep = "\t")

# ---- figures ---------------------------------------------------------------------------------
lv <- rev(t6$subtype)
pp <- perm %>% mutate(subtype = factor(subtype, levels = lv))
p6a <- ggplot(t6, aes(y = factor(subtype, levels = lv))) +
  geom_point(data = pp, aes(x = frac, y = subtype), colour = "grey65", size = 1.2, position = position_jitter(height = 0.12, seed = CFG$seed)) +
  geom_point(aes(x = rescue_fraction), colour = GROUP_COLS["CORT_Ket"], size = 3) +
  geom_text(aes(x = rescue_fraction, label = sprintf("score %+.2f, p=%.2f", Rescue_Score, rescue_perm_p)), nudge_y = 0.32, size = 2.2) +
  labs(x = "Fraction of CORT-altered genes normalised toward control in CORT+ketamine",
       y = NULL, title = "Ketamine rescue by neuronal subtype",
       subtitle = "Blue = observed; grey = 9 CORT/CORT+Ket label permutations (regression-to-the-mean null)") +
  theme_pub(8) + scale_x_continuous(expand = expansion(mult = c(0.03, 0.15)))
save_fig(p6a, "Fig6A_rescue_score", 7, 4.6)

cat_tab <- gl %>% dplyr::count(subtype, category) %>% group_by(subtype) %>% mutate(frac = n / sum(n)) %>% ungroup() %>%
  mutate(subtype = factor(subtype, levels = lv))
p6b1 <- ggplot(cat_tab, aes(category, subtype, fill = frac)) + geom_tile(colour = "white") +
  geom_text(aes(label = sprintf("%.0f%%", 100 * frac)), size = 2.4) +
  scale_fill_gradient(low = "white", high = "#2166AC", name = "Fraction\nof genes") +
  labs(x = "r = (CORT+Ket - Control) / (CORT - Control)", y = NULL, title = "Rescue categories of CORT-altered genes") +
  theme_pub(8) + theme(axis.text.x = element_text(angle = 25, hjust = 1), axis.line = element_blank())
top_st <- t6$subtype[1]
f <- fits[[top_st]]; gtop <- obs[[top_st]]$genes %>% arrange(P_cort) %>% head(30)
gmx <- f$group_means[gtop$gene, intersect(c("Control", "CORT", "CORT_Ket", "Ket"), colnames(f$group_means))]
gmz <- t(scale(t(gmx)))
gdf <- as.data.frame(as.table(gmz)); names(gdf) <- c("gene", "group", "z")
gdf$gene <- factor(gdf$gene, levels = rev(gtop$gene[order(gtop$d_cort)]))
p6b2 <- ggplot(gdf, aes(group, gene, fill = z)) + geom_tile() +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", name = "Row z\n(logCPM)") +
  scale_x_discrete(labels = c(Control = "Veh+Sal", CORT = "CORT+Sal", CORT_Ket = "CORT+Ket", Ket = "Veh+Ket")) +
  labs(x = NULL, y = NULL, title = sprintf("Top 30 CORT genes: %s", top_st)) +
  theme_pub(7) + theme(axis.text.x = element_text(angle = 30, hjust = 1), axis.line = element_blank())
save_fig(p6b1 + p6b2 + plot_layout(widths = c(1.3, 0.8)), "Fig6B_rescue_heatmap", 11, 5.5)

sc <- t6 %>% left_join(t4[, .(subtype, CVS)], by = "subtype") %>% left_join(t5[, .(subtype, SDS)], by = "subtype")
rho <- cor(sc$CVS, sc$Rescue_Score, method = "spearman")
p6c <- ggplot(sc, aes(CVS, Rescue_Score, label = subtype)) + geom_hline(yintercept = 0, linetype = 2, linewidth = 0.3) +
  geom_point(aes(fill = SDS), shape = 21, size = 3.2) +
  ggrepel::geom_text_repel(size = 2.4, seed = CFG$seed) +
  scale_fill_gradient2(low = "#B2182B", mid = "white", high = "#2166AC", name = "SDS") +
  labs(x = "Corticosterone Vulnerability Score", y = "Ketamine Rescue Score (observed - permutation mean)",
       title = sprintf("Rescue vs vulnerability (Spearman rho = %.2f, n = %d)", rho, nrow(sc))) + theme_pub(8)
save_fig(p6c, "Fig6C_rescue_vs_vulnerability", 6, 4.8)
print(as.data.frame(t6[, c("subtype", "n_cort_genes", "rescue_fraction", "null_mean", "rescue_perm_p", "Rescue_Score", "module_rescue_frac")]))
