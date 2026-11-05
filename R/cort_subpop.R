# =============================================================================
# R/cort_subpop.R - helpers for the CORT sub-population module (scripts 11-13)
#
# Populations are defined at two levels, both restricted to PFC cells:
#   "class"   : major cell classes from the atlas (02). Neuronal classes keep only
#               the neurons retained by 03 (glia-contaminated and library-specific
#               subclusters removed), so class- and subtype-level neurons agree.
#   "subtype" : neuronal subtypes from 03 (status "analysed").
# A population is considered if it has >= cort_subpop$min_class_cells PFC cells.
# Whether it is testable (>= 2 Control and >= 2 CORT animals with >= min cells)
# is decided by fit_pseudobulk() in R/de_functions.R.
# =============================================================================
build_pfc_populations <- function() {
  cs <- CFG$cort_subpop
  atlas <- readRDS("data/processed/02_atlas.rds")
  neu <- readRDS("data/processed/03_neurons.rds")
  neu <- subset(neu, subset = subtype_status == "analysed")
  is_neuron_class <- atlas$celltype %in% c("Excitatory_neurons", "Inhibitory_neurons")
  keep <- (!is_neuron_class | colnames(atlas) %in% colnames(neu)) &
          atlas$celltype != "Sample_specific_excluded" & atlas$region == cs$scope
  obj <- subset(atlas, cells = colnames(atlas)[keep])
  obj <- DietSeurat(obj, layers = c("counts", "data"), dimreducs = NULL)
  obj$pop_class <- as.character(obj$celltype)
  obj$pop_subtype <- NA_character_
  m <- intersect(colnames(obj), colnames(neu))
  obj$pop_subtype[match(m, colnames(obj))] <- as.character(neu$subtype[m])
  rm(atlas, neu); gc()
  obj
}

# Table of populations: level, name, n PFC cells; filtered by min_class_cells
population_table <- function(obj) {
  a <- data.frame(level = "class", population = obj$pop_class)
  b <- data.frame(level = "subtype", population = obj$pop_subtype[!is.na(obj$pop_subtype)])
  rbind(a, b) %>% dplyr::count(level, population, name = "n_cells_pfc") %>%
    dplyr::filter(n_cells_pfc >= CFG$cort_subpop$min_class_cells) %>% arrange(level, desc(n_cells_pfc))
}

# Cells of a population
pop_cells <- function(obj, level, population) {
  v <- if (level == "class") obj$pop_class else obj$pop_subtype
  colnames(obj)[!is.na(v) & v == population]
}

# Seurat object with $subtype = population label for one level (for build_animal_pb)
with_level <- function(obj, level) {
  o <- subset(obj, cells = colnames(obj)[!is.na(if (level == "class") obj$pop_class else obj$pop_subtype)])
  o$subtype <- if (level == "class") o$pop_class else o$pop_subtype
  o
}

# -----------------------------------------------------------------------------
# fit_population(): three complementary CORT contrasts per population.
#   CORT_vs_Control : CORT+saline vs vehicle+saline (2 vs 2 animals) - primary
#   CORTKet_vs_Ket  : CORT+ketamine vs vehicle+ketamine (3 vs 3) - CORT effect in
#                     a ketamine background (attenuated if ketamine rescues)
#   CORT_main       : additive 2x2 factorial ~ cort + ket (all animals); the
#                     average CORT effect across saline/ketamine backgrounds.
#                     Needed for astrocytes, microglia, OPCs, pericytes and SMCs:
#                     vehicle+saline animal #9947 has < 5 PFC cells of these
#                     classes, so CORT_vs_Control is not estimable for them
#                     (it is estimable for oligodendrocytes and endothelial cells).
# Each contrast is reported only when every arm it uses has >= min_n animals with
# >= min_cells cells. voomWithQualityWeights in both models.
# -----------------------------------------------------------------------------
fit_population <- function(cnt, meta, min_cells = CFG$de$min_cells_pseudobulk, min_n = 2) {
  meta <- meta[meta$n_cells >= min_cells, , drop = FALSE]
  ng <- table(factor(meta$group, levels = GROUPS))
  out <- list(n_per_group = as.list(ng), meta = meta, tabs = list())
  if (nrow(meta) < 4) return(out)
  y <- DGEList(as.matrix(cnt[, meta$key, drop = FALSE]))
  grp <- factor(meta$group, levels = GROUPS[ng > 0])
  dA <- model.matrix(~ 0 + grp); colnames(dA) <- levels(grp)
  ke <- filterByExpr(y, design = dA, min.count = 5, min.total.count = 15)
  y <- calcNormFactors(y[ke, , keep.lib.sizes = FALSE])
  tt_of <- function(fit2, cn) { tt <- topTable(fit2, coef = cn, number = Inf, sort.by = "none")
    data.frame(gene = rownames(tt), logFC = tt$logFC, AveExpr = tt$AveExpr, t = tt$t, P.Value = tt$P.Value, adj.P.Val = tt$adj.P.Val) }
  # model A: cell means
  want <- c(CORT_vs_Control = "CORT-Control", CORTKet_vs_Ket = "CORT_Ket-Ket",
            CORTKet_vs_CORT = "CORT_Ket-CORT", Ket_vs_Control = "Ket-Control")
  okA <- want[sapply(want, function(x) all(ng[strsplit(x, "-")[[1]]] >= min_n))]
  if (length(okA) && nrow(dA) - ncol(dA) >= 2) {
    vA <- voomWithQualityWeights(y, dA); fA <- lmFit(vA, dA)
    cm <- makeContrasts(contrasts = okA, levels = dA); colnames(cm) <- names(okA)
    f2 <- eBayes(contrasts.fit(fA, cm), robust = TRUE)
    for (cn in names(okA)) out$tabs[[cn]] <- tt_of(f2, cn)
    out$vA <- vA; out$designA <- dA
    out$group_means <- sapply(levels(grp), function(g) rowMeans(vA$E[, grp == g, drop = FALSE]))
  }
  # model B: additive factorial
  cort <- as.integer(meta$group %in% c("CORT", "CORT_Ket")); ket <- as.integer(meta$group %in% c("Ket", "CORT_Ket"))
  if (sum(cort) >= min_n && sum(!cort) >= min_n && length(unique(ket)) == 2) {
    dB <- model.matrix(~ cort + ket)
    if (qr(dB)$rank == ncol(dB) && nrow(dB) - ncol(dB) >= 2) {
      vB <- voomWithQualityWeights(y, dB); f2 <- eBayes(lmFit(vB, dB), robust = TRUE)
      out$tabs$CORT_main <- tt_of(f2, "cort"); out$vB <- vB; out$designB <- dB
    }
  }
  out
}

POP_LABEL <- function(level, population) ifelse(level == "class", paste0("[class] ", population), population)
