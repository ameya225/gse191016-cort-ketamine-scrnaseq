#!/usr/bin/env Rscript
# =============================================================================
# 08_prioritization.R - Composite MDD-Relevance Score
#   A = Corticosterone Vulnerability Score (Table 4)
#   B = Synaptic Dysfunction Score (Table 5)
#   C = PCP Dysregulation Score (Table 7)
#   D = Ketamine Rescue Score (Table 6)
# Each score is min-max scaled across subtypes; composite = mean of available
# scaled scores (a subtype missing a score is flagged, not imputed).
# Robustness: (i) rank-mean composite, (ii) leave-one-score-out composites,
# reported as the rank range of each subtype.
#   out: results/tables/Table8_integrated_prioritization.tsv
#        results/figures/Fig8A_prioritization, FigS8_rank_robustness
# =============================================================================
source("R/utils.R")
set_seed(8)
t4 <- fread("results/tables/Table4_cort_vulnerability.tsv")[, .(subtype, CVS, n_cells_ctrl, n_cells_cort)]
t5 <- fread("results/tables/Table5_synaptic_dysfunction.tsv")[, .(subtype, SDS, n_modules_down)]
t6 <- fread("results/tables/Table6_ketamine_rescue.tsv")[, .(subtype, Rescue_Score, rescue_perm_p)]
t7 <- fread("results/tables/Table7_pcp_results.tsv")[, .(subtype, PDS)]
d <- Reduce(function(a, b) merge(a, b, by = "subtype", all = TRUE), list(t4, t5, t6, t7))
sc <- c(A_CVS = "CVS", B_SDS = "SDS", C_PDS = "PDS", D_Rescue = "Rescue_Score")
for (k in names(sc)) d[[paste0("norm_", k)]] <- { x <- d[[sc[k]]]; out <- rep(NA_real_, length(x)); ok <- !is.na(x); out[ok] <- mm(x[ok]); out }
nc <- paste0("norm_", names(sc))
d$n_scores <- rowSums(!is.na(d[, ..nc]))
d$MDD_Relevance <- rowMeans(d[, ..nc], na.rm = TRUE)
rk <- sapply(sc, function(v) rank(-d[[v]], na.last = "keep"))
d$rank_mean_composite <- rowMeans(rk, na.rm = TRUE)
loo <- sapply(names(sc), function(k) rank(-rowMeans(d[, setdiff(nc, paste0("norm_", k)), with = FALSE], na.rm = TRUE)))
d$rank_main <- rank(-d$MDD_Relevance)
d$rank_LOO_min <- apply(loo, 1, min); d$rank_LOO_max <- apply(loo, 1, max)
d$rank_by_rankmean <- rank(d$rank_mean_composite)
d <- d[order(-MDD_Relevance)]
save_tab(d[, lapply(.SD, function(x) if (is.double(x)) signif(x, 4) else x)], "Table8_integrated_prioritization")

top <- head(d$subtype, 3)
p8 <- ggplot(d, aes(SDS, Rescue_Score)) +
  geom_hline(yintercept = 0, linetype = 3, linewidth = 0.3) + geom_vline(xintercept = 0, linetype = 3, linewidth = 0.3) +
  geom_point(aes(size = PDS, fill = MDD_Relevance), shape = 21, colour = "black", stroke = 0.3) +
  geom_point(data = d[is.na(PDS)], aes(fill = MDD_Relevance), shape = 24, size = 2.5) +
  ggrepel::geom_text_repel(aes(label = subtype, fontface = ifelse(subtype %in% top, "bold", "plain")),
                           size = 2.6, seed = CFG$seed, box.padding = 0.5) +
  scale_fill_viridis_c(option = "magma", direction = -1, name = "Composite\nMDD-relevance") +
  scale_size_continuous(range = c(2, 8), name = "PCP dysregulation\n(mean |t|)") +
  labs(x = "Synaptic Dysfunction Score (CORT lowers synaptic programmes ->)",
       y = "Ketamine Rescue Score (observed - permutation null)",
       title = "Integrated neuronal prioritisation",
       subtitle = "Bold = top 3 composite; triangle = PCP score not assessable (no PCP gene passed expression filter)") +
  theme_pub(9)
save_fig(p8, "Fig8A_prioritization", 7.5, 6)

rr <- d[, .(subtype, rank_main, rank_LOO_min, rank_LOO_max, rank_by_rankmean)]
rr$subtype <- factor(rr$subtype, levels = rev(rr$subtype))
ps <- ggplot(rr, aes(y = subtype)) + geom_errorbarh(aes(xmin = rank_LOO_min, xmax = rank_LOO_max), height = 0.25, colour = "grey50") +
  geom_point(aes(x = rank_main), size = 2.5) + geom_point(aes(x = rank_by_rankmean), shape = 4, size = 2.5, colour = "#B2182B") +
  scale_x_reverse(breaks = 1:nrow(rr)) +
  labs(x = "Rank (1 = highest priority)", y = NULL, title = "Rank robustness",
       subtitle = "Dot = main composite; bar = leave-one-score-out range; x = rank-mean composite") + theme_pub(8)
save_fig(ps, "FigS8_rank_robustness", 5.5, 4)
print(d[, .(subtype, CVS = round(CVS, 2), SDS = round(SDS, 2), PDS = round(PDS, 2), Rescue = round(Rescue_Score, 3), MDD = round(MDD_Relevance, 2), rank_LOO_min, rank_LOO_max, rank_by_rankmean)])
