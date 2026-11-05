# CORT sub-population module (GSE191016)

This module answers three questions about chronic corticosterone (CORT) in mouse PFC:

1. Which sub-populations show overall transcriptomic change?
2. Which show synaptic-programme change?
3. Is PSD-95 (*Dlg4*) dysregulated, and in which cell types?

It runs on top of the core pipeline in this folder (see `README.md`).

## Run

```bash
conda activate freitas-r              # or: bash env/setup_env.sh first
bash run_cort_subpop.sh               # about 5 min once the core pipeline outputs exist
open report/CORT_subpopulations_report.html
```

If `data/processed/03_neurons.rds` or `results/tables/Module_gene_sets.tsv` is missing, `run_cort_subpop.sh` first runs core steps 00-05, which re-download GEO GSE191016.

## Files

| File | Purpose |
|---|---|
| `config/config.yaml` → `cort_subpop:` | all parameters for this module (populations, classifier settings, GR-target / clock / PSD-95-complex gene lists) |
| `R/cort_subpop.R` | population definitions (`build_pfc_populations`) and the three-contrast model (`fit_population`) |
| `scripts/11_cort_overall.R` | pseudobulk DE, camera GO:BP, p-value calibration, animal-pair separability → T1, T2, F1A-D |
| `scripts/12_cort_modules.R` | limma *fry* module tests: GR targets, clock, 10 synaptic modules, IEG, PSD-95 partners → T3, T4, F2A-B, F3A-B |
| `scripts/13_psd95.R` | Dlg4 baseline, per-animal CPM and detection, CORT effects with CIs, MAGUK / PSD-95 complex genes, Dlg4 vs synaptic change → T5-T7, F4A-E |
| `scripts/14_cort_summary.R` | rule-based evidence tiers per population → T8, F5 |
| `report/cort_subpop_report.Rmd` | HTML report; every number is read from `results/cort_subpop/tables` |
| `results/cort_subpop/tables`, `figures` | all outputs (figures as SVG + 300-dpi PNG) |
| `results/cort_subpop/fits_overall.rds`, `pfc_populations.rds` | saved intermediates (limma fits; PFC Seurat object) |

## Design decisions

- **PFC only.** The BLA CORT+saline arm loses essentially all neurons to QC.
- **Animal = replicate.** Counts are summed per animal × population and modelled with limma-voom plus sample quality weights.
- **Three CORT contrasts:**
  - CORT vs Control (2 vs 2, saline background);
  - CORT+Ket vs Ket (3 vs 3, ketamine background);
  - CORT main effect from an additive 2×2 model (all animals).

  Vehicle+saline animal #9947 has fewer than 5 PFC cells of astrocytes, microglia, OPCs, pericytes and SMCs. For those classes CORT vs Control is not estimable and the other two contrasts carry the inference.
- **Animal-pair separability.** A cross-validated LDA classifier separates each pair of animals. The CORT effect is measured as the separability of CORT-vs-vehicle pairs in excess of same-arm pairs. This turns animal-to-animal noise into the null instead of letting it inflate a cell-level test.
- **Positive control.** GR-target and circadian-clock modules were fixed before testing. They show which cells registered the CORT exposure at all.

## Key results (details in the report)

- **No neuronal population shows a transcriptome-wide or GR/clock CORT signature.**
- **Vascular and glial cells carry the CORT signature.** Endothelial cells, pericytes, astrocytes, microglia and oligodendrocytes show lower GR-target and clock-output genes (module FDR < 0.1). Endothelial cells replicate this across all three contrasts.
- **Synaptic modules:** lower in neurons in the 2 vs 2 saline contrast only. No module reaches FDR < 0.1, and the effect does not replicate in the better-powered contrasts.
- **PSD-95 (*Dlg4*):** no change at FDR < 0.1 in any population. In pooled excitatory neurons, changes larger than about 1.3-fold are excluded.
