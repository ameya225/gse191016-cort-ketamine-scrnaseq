#!/usr/bin/env Rscript
# =============================================================================
# 14_cort_summary.R - one row per PFC population joining the three questions:
#   (1) overall transcriptomic change, (2) CORT read-outs and synaptic modules,
#   (3) PSD-95 (Dlg4). Evidence tiers are rule-based (stated in the table):
#   "CORT read-out (FDR<0.1)" : GR-target or clock module fry FDR < 0.1 in any CORT contrast
#   "Transcriptome-wide"       : >= 10 genes FDR < 0.1 in a contrast, or a Delta-AUC
#                                interval entirely above 0 in either background
#   "No detectable effect"     : neither
#   out: <outdir>/tables/T8_population_summary.tsv; <outdir>/figures/F5_summary
# =============================================================================
source("R/utils.R"); source("R/cort_subpop.R")
cs <- CFG$cort_subpop; OUT <- cs$outdir
rt <- function(n) fread(file.path(OUT, "tables", paste0(n, ".tsv")))
pops <- rt("T1_populations"); pops$key <- paste(pops$level, pops$population, sep = "::"); pops$label <- POP_LABEL(pops$level, pops$population)
t2 <- rt("T2_overall_impact"); t3 <- rt("T3_module_effects"); t4 <- rt("T4_synaptic_summary"); t6 <- rt("T6_dlg4_cort")

ov <- t2[!is.na(contrast)][, .(max_FDR10_genes = max(n_FDR10), max_frac_p05 = max(frac_p05), max_pi1 = max(pi1)), by = key]
sp <- unique(t2[, .(key, dS = delta_auc_saline, dSlo = delta_auc_lo_saline, dK = delta_auc_ketamine, dKlo = delta_auc_lo_ketamine)])
ro <- t3[module %in% c("GR_targets", "Clock_output", "Clock_antiphase")][, .SD[which.min(fdr)], by = .(key, module)][
  , .(key, module, txt = sprintf("%s %s (FDR %.2g, %s)", sub("_", " ", module), direction, fdr, contrast), fdr)]
ro_best <- ro[, .(cort_readout_min_fdr = min(fdr), cort_readout_best = txt[which.min(fdr)],
                  cort_readout_hits = paste(txt[fdr < 0.1], collapse = "; ")), by = key]
sy <- dcast(t4[, .(key, contrast, synaptic_mean_logFC)], key ~ contrast, value.var = "synaptic_mean_logFC")
setnames(sy, setdiff(names(sy), "key"), paste0("synaptic_lfc_", setdiff(names(sy), "key")))
sy <- merge(sy, t4[, .(synaptic_min_fdr = min(min_fdr)), by = key], by = "key")
dl <- t6[reason == "tested"][, .(dlg4_min_p = min(P.Value), dlg4_min_fdr = min(adj.P.Val),
                                 dlg4_lfc_main = logFC[contrast == "CORT_main"][1], dlg4_lfc_saline = logFC[contrast == "CORT_vs_Control"][1],
                                 dlg4_lfc_ketamine = logFC[contrast == "CORTKet_vs_Ket"][1]), by = key]
s <- Reduce(function(a, b) merge(a, b, by = "key", all.x = TRUE), list(pops, ov, sp, ro_best, sy, dl))
s[, tier := fifelse(!is.na(cort_readout_min_fdr) & cort_readout_min_fdr < 0.1, "CORT read-out (FDR<0.1)",
             fifelse((!is.na(max_FDR10_genes) & max_FDR10_genes >= 10) | (!is.na(dSlo) & dSlo > 0) | (!is.na(dKlo) & dKlo > 0),
                     "Transcriptome-wide", "No detectable effect"))]
s <- s[order(tier != "CORT read-out (FDR<0.1)", cort_readout_min_fdr, -n_cells_pfc)]
fwrite(s[, lapply(.SD, function(x) if (is.double(x)) signif(x, 3) else x)], file.path(OUT, "tables", "T8_population_summary.tsv"), sep = "\t")

# ---- figure: evidence matrix ------------------------------------------------------------------------
m <- s[, .(label, level,
  `Genes FDR<0.1\n(max over contrasts)` = max_FDR10_genes,
  `Delta-AUC\nketamine bg` = dK,
  `GR targets\n-log10 FDR` = -log10(t3[module == "GR_targets"][, .(f = min(fdr)), by = key][match(s$key, key)]$f),
  `Clock output\n-log10 FDR` = -log10(t3[module == "Clock_output"][, .(f = min(fdr)), by = key][match(s$key, key)]$f),
  `Synaptic modules\nmean logFC (saline)` = synaptic_lfc_CORT_vs_Control,
  `Synaptic modules\nmean logFC (factorial)` = synaptic_lfc_CORT_main,
  `Dlg4 logFC\n(factorial)` = dlg4_lfc_main)]
ml <- melt(m, id.vars = c("label", "level"), variable.name = "metric")
ml[, scaled := { v <- value; r <- max(abs(v), na.rm = TRUE); if (!is.finite(r) || r == 0) v * 0 else v / r }, by = metric]
ml[, label := factor(label, levels = rev(s$label))]
p5 <- ggplot(ml, aes(metric, label, fill = scaled)) + geom_tile(colour = "white") +
  geom_text(aes(label = ifelse(is.na(value), "", ifelse(grepl("^Genes", metric), sprintf("%.0f", value), sprintf("%.2f", value)))), size = 2.2) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", limits = c(-1, 1), na.value = "grey92", name = "Scaled\n(per column)") +
  geom_hline(yintercept = nrow(s) - sum(s$tier == "CORT read-out (FDR<0.1)") + 0.5, linewidth = 0.5) +
  labs(x = NULL, y = NULL, title = "Which PFC populations are impacted by CORT? Evidence matrix",
       subtitle = "Rows above the line: GR-target or clock module FDR < 0.1. -log10 FDR: 1 = FDR 0.1. Grey = not estimable.") +
  theme_pub(8) + theme(axis.line = element_blank(), axis.ticks = element_blank(), axis.text.x = element_text(size = 6.5))
ggsave(file.path(OUT, "figures", "F5_summary.png"), plot = p5, width = 10, height = 0.3 * nrow(s) + 2.2, dpi = 300, bg = "white")
ggsave(file.path(OUT, "figures", "F5_summary.svg"), plot = p5, width = 10, height = 0.3 * nrow(s) + 2.2, bg = "white")
print(s[, .(label, tier, cort_readout_best, max_FDR10_genes, synaptic_lfc_CORT_vs_Control, dlg4_lfc_main, dlg4_min_p)])
