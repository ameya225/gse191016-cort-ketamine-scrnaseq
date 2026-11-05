#!/usr/bin/env Rscript
# =============================================================================
# 11_cort_overall.R - Which PFC sub-populations show overall transcriptomic
# change under chronic CORT? (all major cell classes + neuronal subtypes)
#
# Per population and per CORT contrast (see fit_population() in R/cort_subpop.R:
# CORT_vs_Control 2v2, CORTKet_vs_Ket 3v3, CORT_main 2x2 factorial):
#  1. Pseudobulk limma-voom at the animal level: genes at FDR < 0.1, genes at
#     nominal p < 0.05 & |logFC| >= 0.25, fraction of genes with p < 0.05 (null
#     expectation 0.05) and pi1 (estimated fraction of non-null genes).
#  2. limma camera on GO:BP (accounts for inter-gene correlation): excess
#     fraction of gene sets with p < 0.05 over the 5% null expectation.
#  3. Animal-pair separability test. An LDA classifier on within-population PCs
#     (5-fold CV, equal random cells per animal, repeated) separates the cells of
#     each PAIR of animals. If CORT changes the transcriptome, CORT-vs-vehicle
#     animal pairs should separate better than same-arm pairs, which only differ
#     by animal/library noise:
#        Delta-AUC = mean AUC(cross-arm pairs) - mean AUC(same-arm pairs)
#     Done in the saline background (Control vs CORT animals; 4 cross, 2 same)
#     and the ketamine background (Ket vs CORT+Ket; 9 cross, 6 same).
#  4. Library-quality context: which animals drive each population.
#   in : data/processed/02_atlas.rds, 03_neurons.rds
#   out: <outdir>/tables/T1_populations.tsv, T1b_cells_per_animal.tsv,
#        T2_overall_impact.tsv (one row per population x contrast),
#        DE_pseudobulk_all_populations.tsv.gz, CAMERA_GOBP_all_populations.tsv.gz,
#        Separability_pairs.tsv; <outdir>/fits_overall.rds
#        <outdir>/figures/F1A_separability, F1B_overall_heatmap,
#        F1C_pvalue_calibration, F1D_pairwise_auc
# =============================================================================
source("R/utils.R"); source("R/de_functions.R"); source("R/genesets.R"); source("R/cort_subpop.R")
suppressPackageStartupMessages({ library(Seurat); library(limma); library(MASS) })
set_seed(11)
cs <- CFG$cort_subpop; sp <- cs$separability; dc <- CFG$de
OUT <- cs$outdir; for (d in c("tables", "figures")) dir.create(file.path(OUT, d), recursive = TRUE, showWarnings = FALSE)
save_fig2 <- function(p, name, w, h) { f <- file.path(OUT, "figures", name)
  ggsave(paste0(f, ".png"), plot = p, width = w, height = h, dpi = 300, bg = "white", limitsize = FALSE)
  ggsave(paste0(f, ".svg"), plot = p, width = w, height = h, bg = "white", limitsize = FALSE) }
save_tab2 <- function(df, name) fwrite(as.data.frame(df), file.path(OUT, "tables", paste0(name, ".tsv")), sep = "\t")
CONTR <- c(CORT_vs_Control = "CORT vs Control (saline, 2v2)", CORTKet_vs_Ket = "CORT+Ket vs Ket (ketamine, 3v3)",
           CORT_main = "CORT main effect (2x2 factorial)")

obj <- build_pfc_populations()
saveRDS(obj, file.path(OUT, "pfc_populations.rds"))
pops <- population_table(obj); pops$key <- paste(pops$level, pops$population, sep = "::")
pops$label <- POP_LABEL(pops$level, pops$population)
log_msg("populations considered: ", nrow(pops))

# cells per animal per population (context for every downstream decision)
cpa <- bind_rows(lapply(seq_len(nrow(pops)), function(i) {
  md <- obj@meta.data[pop_cells(obj, pops$level[i], pops$population[i]), ]
  md %>% dplyr::count(group, mouse_id) %>% mutate(key = pops$key[i], label = pops$label[i])
}))
save_tab2(cpa, "T1b_cells_per_animal")

# ---- 1. pseudobulk ----------------------------------------------------------------------
fits <- list()
for (lv in c("class", "subtype")) {
  o <- with_level(obj, lv); pb <- build_animal_pb(o, "pooled")    # obj is PFC-only already
  for (p in pops$population[pops$level == lv]) fits[[paste(lv, p, sep = "::")]] <- fit_population(pb$counts, pb$meta[pb$meta$subtype == p, ])
}
saveRDS(fits, file.path(OUT, "fits_overall.rds"))
de_all <- bind_rows(lapply(names(fits), function(k) bind_rows(lapply(names(fits[[k]]$tabs), function(cn)
  data.frame(key = k, contrast = cn, fits[[k]]$tabs[[cn]])))))
fwrite(de_all, file.path(OUT, "tables", "DE_pseudobulk_all_populations.tsv.gz"), sep = "\t")

# ---- 2. camera ------------------------------------------------------------------------------
go_bp <- get_go_sets("BP"); go_terms <- attr(go_bp, "terms")
camera_for <- function(f, cn) {
  if (cn == "CORT_main") { v <- f$vB; d <- f$designB; con <- setNames(c(0, 1, 0), colnames(d)) }
  else { v <- f$vA; d <- f$designA; g <- strsplit(c(CORT_vs_Control = "CORT-Control", CORTKet_vs_Ket = "CORT_Ket-Ket")[cn], "-")[[1]]
         con <- setNames(rep(0, ncol(d)), colnames(d)); con[g] <- c(1, -1) }
  idx <- ids2indices(go_bp, rownames(v)); idx <- idx[lengths(idx) >= 15]
  camera(v, idx, design = d, contrast = con, inter.gene.cor = NA, sort = FALSE)
}
cam <- bind_rows(lapply(names(fits), function(k) bind_rows(lapply(intersect(names(CONTR), names(fits[[k]]$tabs)), function(cn) {
  r <- camera_for(fits[[k]], cn); data.frame(key = k, contrast = cn, pathway = rownames(r), term = go_terms[rownames(r)], r, row.names = NULL) }))))
fwrite(cam, file.path(OUT, "tables", "CAMERA_GOBP_all_populations.tsv.gz"), sep = "\t")

# ---- 3. animal-pair separability ------------------------------------------------------------------
auc_rank <- function(score, y) { r <- rank(score); n1 <- sum(y); n0 <- sum(!y); (sum(r[y]) - n1 * (n1 + 1) / 2) / (n1 * n0) }
cv_auc <- function(X, y, k) {
  folds <- sample(rep(seq_len(k), length.out = length(y))); s <- numeric(length(y))
  for (f in seq_len(k)) { tr <- folds != f
    m <- tryCatch(lda(X[tr, , drop = FALSE], grouping = y[tr]), error = function(e) NULL)
    s[!tr] <- if (is.null(m)) 0.5 else predict(m, X[!tr, , drop = FALSE])$posterior[, "TRUE"] }
  auc_rank(s, y)
}
BACKGROUNDS <- list(saline = c("Control", "CORT"), ketamine = c("Ket", "CORT_Ket"))
sep_pairs <- list()
separability <- function(k, bg) {
  arms <- BACKGROUNDS[[bg]]; lv <- sub("::.*", "", k); p <- sub("^[^:]+::", "", k)
  cells <- pop_cells(obj, lv, p); md <- obj@meta.data[cells, ]
  cells <- cells[md$group %in% arms]; md <- obj@meta.data[cells, ]
  na <- table(as.character(md$mouse_id)); ok <- names(na)[na >= sp$min_cells_per_animal]
  arm <- unique(md[, c("mouse_id", "group")]); arm <- setNames(arm$group, as.character(arm$mouse_id))
  if (sum(arm[ok] == arms[1]) < 2 || sum(arm[ok] == arms[2]) < 2) return(data.frame(key = k, background = bg, sep_testable = FALSE))
  sub <- subset(obj, cells = cells[as.character(md$mouse_id) %in% ok])
  sub <- FindVariableFeatures(sub, nfeatures = sp$n_hvg, verbose = FALSE)
  hv <- setdiff(VariableFeatures(sub), grep("^(mt-|Rp[sl]\\d)", rownames(sub), value = TRUE))
  sub <- ScaleData(sub, features = hv, verbose = FALSE)
  sub <- RunPCA(sub, features = hv, npcs = sp$n_pcs, seed.use = CFG$seed, verbose = FALSE)
  pcs <- Embeddings(sub, "pca"); mouse <- as.character(sub$mouse_id)
  n_take <- min(sp$max_cells_per_animal, min(table(mouse)))
  prs <- combn(ok, 2, simplify = FALSE); cross <- sapply(prs, function(pr) arm[pr[1]] != arm[pr[2]])
  set.seed(CFG$seed)
  reps <- t(replicate(sp$n_rep, { take <- unlist(lapply(ok, function(m) sample(which(mouse == m), n_take)))
    sapply(prs, function(pr) { ii <- take[mouse[take] %in% pr]; cv_auc(pcs[ii, , drop = FALSE], mouse[ii] == pr[1], sp$n_folds) }) }))
  colnames(reps) <- sapply(prs, paste, collapse = "_vs_")
  d <- rowMeans(reps[, cross, drop = FALSE]) - rowMeans(reps[, !cross, drop = FALSE])
  sep_pairs[[paste(k, bg)]] <<- data.frame(key = k, background = bg, pair = colnames(reps), cross_arm = cross, mean_auc = colMeans(reps))
  data.frame(key = k, background = bg, sep_testable = TRUE, n_animals = length(ok), cells_per_animal = n_take,
             auc_cross_arm = mean(reps[, cross]), auc_within_arm = mean(reps[, !cross]),
             delta_auc = mean(d), delta_auc_lo = unname(quantile(d, 0.025)), delta_auc_hi = unname(quantile(d, 0.975)))
}
sep <- bind_rows(lapply(pops$key, function(k) bind_rows(lapply(names(BACKGROUNDS), function(bg) separability(k, bg)))))
save_tab2(bind_rows(sep_pairs), "Separability_pairs")

# ---- 4. metrics (population x contrast) -------------------------------------------------------------
met <- bind_rows(lapply(names(fits), function(k) bind_rows(lapply(intersect(names(CONTR), names(fits[[k]]$tabs)), function(cn) {
  tt <- fits[[k]]$tabs[[cn]]; cc <- cam[cam$key == k & cam$contrast == cn, ]
  data.frame(key = k, contrast = cn, genes_tested = nrow(tt), n_FDR10 = sum(tt$adj.P.Val < dc$fdr),
             n_nominal = sum(tt$P.Value < 0.05 & abs(tt$logFC) >= dc$min_abs_lfc),
             frac_p05 = mean(tt$P.Value < 0.05), pi1 = 1 - propTrueNull(tt$P.Value, method = "lfdr"),
             camera_excess = mean(cc$PValue < 0.05) - 0.05, n_GO_FDR10 = sum(cc$FDR < 0.1))
}))))
ng <- bind_rows(lapply(names(fits), function(k) data.frame(key = k, as.data.frame(fits[[k]]$n_per_group))))
names(ng)[-1] <- paste0("n_animals_", names(ng)[-1])
sepw <- sep %>% dplyr::filter(sep_testable) %>% dplyr::select(key, background, delta_auc, delta_auc_lo, delta_auc_hi, auc_cross_arm, auc_within_arm) %>%
  pivot_wider(names_from = background, values_from = -c(key, background), names_glue = "{.value}_{background}")
t2 <- pops %>% left_join(ng, by = "key") %>% left_join(met, by = "key") %>% left_join(sepw, by = "key") %>% arrange(level, desc(n_cells_pfc))
save_tab2(pops, "T1_populations")
save_tab2(t2 %>% mutate(across(where(is.double), ~ signif(.x, 4))), "T2_overall_impact")

# ---- figures ------------------------------------------------------------------------------------------
lab_order <- pops$label[order(pops$level, -pops$n_cells_pfc)]
d1 <- sep %>% dplyr::filter(sep_testable) %>% left_join(pops[, c("key", "label", "level")], by = "key") %>%
  mutate(label = factor(label, levels = rev(lab_order)),
         background = factor(background, levels = c("saline", "ketamine"), labels = c("Saline background: CORT vs Control animals", "Ketamine background: CORT+Ket vs Ket animals")))
p1a <- ggplot(d1, aes(delta_auc, label, colour = level)) + geom_vline(xintercept = 0, linetype = 2, linewidth = 0.3) +
  geom_errorbar(aes(xmin = delta_auc_lo, xmax = delta_auc_hi), width = 0.25, orientation = "y") + geom_point(size = 2.4) +
  facet_wrap(~background) + scale_colour_manual(values = c(class = "#004585", subtype = "#EB1700"), name = NULL) +
  labs(x = "Delta-AUC = AUC(cross-arm animal pairs) - AUC(same-arm animal pairs)", y = NULL,
       title = "Animal-pair separability: is CORT a larger transcriptomic effect than animal-to-animal noise?",
       subtitle = sprintf("LDA on %d within-population PCs, %d-fold CV, <= %d cells/animal, %d repeats; bars = 95%% of repeats; > 0 = CORT effect",
                          sp$n_pcs, sp$n_folds, sp$max_cells_per_animal, sp$n_rep)) + theme_pub(8)
save_fig2(p1a, "F1A_separability", 10, 0.3 * length(unique(d1$label)) + 1.8)

pp <- bind_rows(sep_pairs) %>% left_join(pops[, c("key", "label")], by = "key") %>%
  mutate(label = factor(label, levels = lab_order), pair_type = ifelse(cross_arm, "CORT vs vehicle animal pair", "Same-arm animal pair"))
p1d <- ggplot(pp, aes(mean_auc, label, colour = pair_type)) +
  geom_point(position = position_jitter(height = 0.15, seed = CFG$seed), size = 1.8, alpha = 0.85) +
  facet_wrap(~background, labeller = as_labeller(c(saline = "Saline background", ketamine = "Ketamine background"))) +
  scale_colour_manual(values = c(`CORT vs vehicle animal pair` = "#EB1700", `Same-arm animal pair` = "grey40"), name = NULL) +
  geom_text(data = pp %>% dplyr::filter(grepl("9947", pair)), aes(label = "9947"), size = 1.8, nudge_y = 0.3, show.legend = FALSE) +
  scale_y_discrete(limits = rev) + labs(x = "Cross-validated AUC separating the two animals' cells", y = NULL,
       title = "Every animal pair, every population (labelled: pairs involving vehicle+saline animal #9947)") +
  theme_pub(8) + theme(legend.position = "bottom")
save_fig2(p1d, "F1D_pairwise_auc", 10, 0.3 * length(unique(pp$label)) + 2)

hm <- t2 %>% dplyr::filter(!is.na(contrast)) %>% dplyr::select(label, contrast, frac_p05, pi1, camera_excess, n_FDR10) %>%
  pivot_longer(c(frac_p05, pi1, camera_excess, n_FDR10)) %>%
  mutate(label = factor(label, levels = rev(lab_order)), contrast = factor(CONTR[contrast], levels = CONTR),
         name = factor(name, levels = c("n_FDR10", "frac_p05", "pi1", "camera_excess"),
                       labels = c("Genes FDR<0.1", "Fraction p<0.05\n(null 0.05)", "pi1", "camera excess\n(null 0)")),
         signal = case_when(name == "Genes FDR<0.1" ~ pmin(value / 10, 1), name == "Fraction p<0.05\n(null 0.05)" ~ pmin(pmax((value - 0.05) / 0.10, 0), 1),
                            name == "pi1" ~ pmin(value / 0.2, 1), TRUE ~ pmin(pmax(value / 0.10, 0), 1)))
p1b <- ggplot(hm, aes(name, label, fill = signal)) + geom_tile(colour = "white") +
  geom_text(aes(label = ifelse(name == "Genes FDR<0.1", as.character(value), sprintf("%.2f", value))), size = 2.2) +
  facet_wrap(~contrast) + scale_fill_gradient(low = "white", high = "#EB1700", limits = c(0, 1), name = "Signal above\nnull (capped)") +
  labs(x = NULL, y = NULL, title = "Pseudobulk evidence for an overall CORT effect, per population and contrast",
       subtitle = "Blank rows = contrast not estimable (fewer than 2 animals with >= 5 cells in an arm)") +
  theme_pub(8) + theme(axis.line = element_blank(), axis.ticks = element_blank(), axis.text.x = element_text(size = 6.5))
save_fig2(p1b, "F1B_overall_heatmap", 12, 0.3 * length(unique(hm$label)) + 2)

ph <- de_all %>% dplyr::filter(contrast %in% names(CONTR)) %>% left_join(pops[, c("key", "label")], by = "key") %>%
  dplyr::filter(grepl("^\\[class\\]", label)) %>% mutate(contrast = factor(CONTR[contrast], levels = CONTR))
p1c <- ggplot(ph, aes(P.Value)) + geom_histogram(breaks = seq(0, 1, 0.05), fill = "grey55", colour = "white") +
  geom_hline(data = ph %>% dplyr::count(label, contrast) %>% mutate(e = n / 20), aes(yintercept = e), colour = "#EB1700", linetype = 2) +
  facet_grid(label ~ contrast, scales = "free_y") +
  labs(x = "Pseudobulk p-value", y = "Genes", title = "p-value calibration, major cell classes",
       subtitle = "Red dashed = expected count with no effect; a real CORT effect gives a spike near p = 0") + theme_pub(7) +
  theme(strip.text.y = element_text(angle = 0, size = 6))
save_fig2(p1c, "F1C_pvalue_calibration", 10, 1.1 * length(unique(ph$label)) + 1.2)
print(as.data.frame(t2[, c("label", "contrast", "n_FDR10", "frac_p05", "pi1", "camera_excess", "delta_auc_saline", "delta_auc_ketamine")]), digits = 3)
