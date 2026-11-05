# =============================================================================
# R/de_functions.R - pseudobulk limma-voom model shared by scripts 04-07.
#
# Unit of replication = ANIMAL (n = 2 Control, 2 CORT, 3 CORT+Ket, 3 Ket).
# PRIMARY scope = PFC. Rationale (see results/tables/Library_quality_diagnostics.tsv):
#   * the BLA CORT-Sal arm is not estimable: after QC, BLA #9970 retains ~0 neurons
#     (80% of its cells form a library-specific cluster) and BLA #9969 retains few;
#   * pooling regions per animal mixes PFC and BLA cells in animal-specific
#     proportions, and adjusting for that proportion with 10 animals produced
#     extrapolated, implausible fold changes (|logFC| > 4 on Gapdh/Aldoa).
# Pooled-region results are produced as a sensitivity analysis (scope = "pooled").
# voomWithQualityWeights down-weights low-quality libraries (e.g. PFC Control
# #9947, 8.3% barcode retention) instead of discarding animals.
# All four arms are fitted jointly so residual variance uses every animal.
# =============================================================================
suppressPackageStartupMessages({ library(edgeR); library(limma) })

CONTRASTS <- c(CORT_vs_Control = "CORT-Control", CORTKet_vs_CORT = "CORT_Ket-CORT",
               CORTKet_vs_Control = "CORT_Ket-Control", Ket_vs_Control = "Ket-Control",
               CORT_main = "(CORT+CORT_Ket)/2-(Control+Ket)/2")
GROUPS <- c("Control", "CORT", "CORT_Ket", "Ket")

# cnt: genes x animals (all subtypes); meta rows for ONE subtype: key, mouse_id, group, n_cells
# group_override: named vector mouse_id -> group (label permutations in 06)
fit_pseudobulk <- function(cnt, meta, group_override = NULL,
                           min_cells = CFG$de$min_cells_pseudobulk, min_n = CFG$de$min_samples_per_group,
                           quality_weights = TRUE) {
  meta <- meta[meta$n_cells >= min_cells, , drop = FALSE]
  if (!is.null(group_override)) meta$group <- unname(group_override[as.character(meta$mouse_id)])
  ng <- table(factor(meta$group, levels = GROUPS))
  if (ng["Control"] < min_n || ng["CORT"] < min_n) return(NULL)
  cnt <- cnt[, meta$key, drop = FALSE]
  grp <- factor(meta$group, levels = GROUPS[ng > 0])
  design <- model.matrix(~ 0 + grp); colnames(design) <- levels(grp)
  y <- DGEList(as.matrix(cnt))
  ke <- filterByExpr(y, design = design, min.count = 5, min.total.count = 15)
  y <- calcNormFactors(y[ke, , keep.lib.sizes = FALSE])
  v <- if (quality_weights) voomWithQualityWeights(y, design) else voom(y, design)
  fit <- lmFit(v, design)
  ok <- sapply(CONTRASTS, function(cn) all(setdiff(all.vars(str2lang(cn)), character(0)) %in% colnames(design)))
  avail <- CONTRASTS[ok]
  cm <- makeContrasts(contrasts = avail, levels = design); colnames(cm) <- names(avail)
  fit2 <- eBayes(contrasts.fit(fit, cm), robust = TRUE)
  tabs <- lapply(setNames(names(avail), names(avail)), function(cn) {
    tt <- topTable(fit2, coef = cn, number = Inf, sort.by = "none")
    data.frame(gene = rownames(tt), logFC = tt$logFC, AveExpr = tt$AveExpr, t = tt$t,
               P.Value = tt$P.Value, adj.P.Val = tt$adj.P.Val)
  })
  gm <- sapply(levels(grp), function(g) rowMeans(v$E[, grp == g, drop = FALSE]))
  sw <- if (!is.null(v$targets$sample.weights)) setNames(v$targets$sample.weights, meta$mouse_id) else NULL
  list(tabs = tabs, v = v, group_means = gm, meta = meta, design = design, sample_weights = sw,
       n_per_group = as.list(ng), df_residual = median(fit2$df.total))
}

# Animal x subtype pseudobulk; scope = "PFC" | "BLA" | "pooled"
build_animal_pb <- function(obj, scope = CFG$de$region_scope) {
  md <- obj@meta.data
  cells <- if (scope == "pooled") rownames(md) else rownames(md)[md$region == scope]
  md <- md[cells, ]
  pb <- pseudobulk(LayerData(obj, "counts")[, cells],
                   data.frame(subtype = as.character(md$subtype), mouse_id = as.character(md$mouse_id)),
                   by = c("subtype", "mouse_id"))
  grp <- unique(md[, c("mouse_id", "group")]); grp$mouse_id <- as.character(grp$mouse_id)
  pb$meta <- pb$meta %>% left_join(grp, by = "mouse_id")
  pb$scope <- scope
  stopifnot(!anyNA(pb$meta$group))
  pb
}

fit_all_subtypes <- function(pb, subtypes, ...) {
  lapply(setNames(subtypes, subtypes), function(st) fit_pseudobulk(pb$counts, pb$meta[pb$meta$subtype == st, ], ...))
}
