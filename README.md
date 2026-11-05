# GSE191016 re-analysis: neuronal vulnerability to chronic corticosterone and ketamine rescue

Re-analysis of Freitas et al. 2024, *Planar cell polarity proteins mediate ketamine-induced restoration of glutamatergic synapses in prefrontal cortical neurons in a mouse model for chronic stress* (PMID 38858386; GEO **GSE191016**). Everything is in R (Seurat 5 / limma / edgeR / fgsea) and can be re-run from the raw GEO files with one command.

## Quick start

```bash
# 1. environment (once)
bash env/setup_env.sh            # creates conda env 'freitas-r' + installs 3 Bioconductor data pkgs into env/Rlib
conda activate freitas-r
# 2. everything: download -> QC -> atlas -> neurons -> DE/scores -> report
bash run_all.sh                  # about 12 min on 8 cores / 32 GB (macOS arm64)
open report/GSE191016_report.html
```

`run_all.sh` stops at the first failing step and writes one log per step to `logs/`. Each script can also be run on its own (`Rscript scripts/05_synaptic.R`, from the project root) once its inputs exist in `data/processed/`.

## Study design (parsed from the GEO SOFT record by script 00)

| Arm (GEO label) | Code | Animals | Libraries |
|---|---|---|---|
| Vehicle + saline (BCD-Sal) | Control | 9901, 9947 | PFC + BLA each |
| CORT + saline (CORT-Sal) | CORT | 9969, 9970 | PFC + BLA each |
| CORT + ketamine (CORT-Ket) | CORT_Ket | 9967, 9968, 9971 | PFC + BLA each |
| Vehicle + ketamine (BCD-Ket) | Ket | 9946, 9949, 9986 | PFC + BLA each |

20 libraries in total: 10 PFC (GSM5737564-73, CellRanger filtered tarballs) and 10 BLA (GSM8231207-16, loose mtx files). All are 10x Chromium, enzymatically dissociated, aligned to mm9.

## Folder structure

```
freitas_gse191016/
├── README.md                 this file
├── run_all.sh                end-to-end driver
├── config/
│   ├── config.yaml           ALL parameters + seed (thresholds documented inline)
│   ├── markers_major.yaml    canonical markers, major classes
│   ├── markers_neuron.yaml   cortical / amygdala / striatal neuron subtype markers
│   ├── gene_sets.yaml        synaptic module definitions (GO ids + curated lists), dissociation IEGs
│   └── cluster_overrides.yaml  versioned manual annotation overrides (with evidence)
├── R/
│   ├── utils.R               config, seeds, palettes, theme, save_fig()/save_tab(), pseudobulk()
│   ├── de_functions.R        animal-level limma-voom model used by scripts 04-07
│   └── genesets.R            offline GO gene sets from org.Mm.eg.db / GO.db
├── scripts/
│   ├── 00_download_geo.R     GEO SOFT -> sample sheet; download matrices; md5 checksums
│   ├── 01_qc.R               QC metrics, scDblFinder, filtering        -> Fig 1A-C, Table 1
│   ├── 02_atlas.R            normalise/HVG/PCA/Harmony/cluster/UMAP    -> Fig 2A-D, Tables 2-3
│   ├── 03_neurons.R          neuron subclustering + annotation          -> Fig 3A-C, Table 2b/3c
│   ├── 04_cort_vulnerability.R  sc-DE, pseudobulk DE, GSEA/camera, distances, CVS -> Fig 4A-C, Table 4
│   ├── 05_synaptic.R         synaptic module scores, SDS               -> Fig 5A-C, Table 5
│   ├── 06_ketamine_rescue.R  rescue score with permutation null         -> Fig 6A-C, Table 6
│   ├── 07_pcp.R              PCP genes / module / correlation, PDS      -> Fig 7A-C, Table 7
│   ├── 08_prioritization.R   composite MDD-relevance score              -> Fig 8A, Table 8
│   └── 09_mechanistic.R      top genes / pathways / biomarkers          -> Table 9a-c
├── report/report.Rmd         final report (all numbers read live from results/tables)
├── report/GSE191016_report.html
├── env/
│   ├── environment.yml       full conda lock (osx-arm64, no build strings)
│   ├── environment_minimal.yml  key packages pinned, cross-platform
│   ├── setup_env.sh          builds env + env/Rlib
│   ├── annotation_tarballs.md5
│   └── sessionInfo.txt
├── data/raw/                 GEO downloads, sample_sheet.tsv, md5sums.tsv     (git-ignored)
├── data/processed/           saved intermediates (see below)                  (git-ignored)
├── results/figures/          every figure as .svg + 300-dpi .png
├── results/tables/           every table as .tsv(.gz)
└── logs/                     one log per step
```

## Saved intermediates (`data/processed/`)

| File | Content | Written by |
|---|---|---|
| `01_cell_qc_all.tsv.gz` | per-barcode QC metrics, thresholds, pass/fail flags, doublet score | 01 |
| `01_qc_filtered.rds` | Seurat object, QC-passed cells, raw counts | 01 |
| `02_atlas.rds` | full atlas (normalised, Harmony, clusters, UMAP, cell type) | 02 |
| `03_neurons.rds` | neuron object with subclusters / subtypes | 03 |
| `go_BP_sets.rds` | cached GO:BP gene sets (15-500 genes) | 04 |
| `04_pseudobulk.rds` | animal x subtype pseudobulk counts (primary scope) | 04 |
| `04_pb_fits.rds`, `04_pb_fits_pooled.rds` | limma fits per subtype (primary, pooled sensitivity) | 04 |
| `05_module_scores.rds` | per-cell synaptic module scores | 05 |

## Figures and tables

| Deliverable | File(s) |
|---|---|
| Fig 1A/B/C | `Fig1A_qc_before`, `Fig1B_qc_after`, `Fig1C_cell_retention` |
| Fig 2A-D | `Fig2A_umap_cluster`, `Fig2B_umap_celltype`, `Fig2C_umap_treatment`, `Fig2D_umap_region` (+ `FigS2_marker_dotplot`) |
| Fig 3A-C | `Fig3A_neuron_umap`, `Fig3B_neuron_subtypes`, `Fig3C_neuron_counts` (+ `FigS3_neuron_marker_dotplot`) |
| Fig 4A-C | `Fig4A_vulnerability_heatmap`, `Fig4B_vulnerability_ranked`, `Fig4C_DEG_counts` (+ `FigS4_cvs_vs_cellnumber`) |
| Fig 5A-C | `Fig5A_synaptic_heatmap`, `Fig5B_module_comparison`, `Fig5C_sds_ranking` |
| Fig 6A-C | `Fig6A_rescue_score`, `Fig6B_rescue_heatmap`, `Fig6C_rescue_vs_vulnerability` |
| Fig 7A-C | `Fig7A_pcp_expression`, `Fig7B_pcp_activity_map`, `Fig7C_pcp_synapse_correlation` |
| Fig 8A | `Fig8A_prioritization` (+ `FigS8_rank_robustness`) |
| Table 1 | `Table1_sample_summary.tsv` (+ `QC_thresholds_per_sample`, `QC_mt_knee`) |
| Table 2 | `Table2_cluster_annotations.tsv`, `Table2b_neuron_subcluster_annotations.tsv` |
| Table 3 | `Table3_marker_genes.tsv`, `Table3b_marker_gene_top10.tsv`, `Table3c_neuron_subcluster_markers.tsv` |
| Table 4 | `Table4_cort_vulnerability.tsv` (+ `DE_pseudobulk_all`, `DE_singlecell_CORT_vs_Control`, `GSEA_GOBP_*`, `CAMERA_GOBP_*`, `Sensitivity_CORT_DE`, `Library_quality_diagnostics`) |
| Table 5 | `Table5_synaptic_dysfunction.tsv` (+ `Module_effects_long`, `Module_gene_sets`) |
| Table 6 | `Table6_ketamine_rescue.tsv` (+ `Rescue_gene_level`, `Rescue_permutations`) |
| Table 7 | `Table7_pcp_results.tsv`, `Table7b_pcp_gene_level.tsv`, `PCP_gene_ranking.tsv` |
| Table 8 | `Table8_integrated_prioritization.tsv` |
| Table 9 | `Table9a_top_genes`, `Table9b_top_pathways`, `Table9c_biomarker_candidates` |

## Key analysis decisions (and why)

1. **Mitochondrial cut-off at 20%.** %mt is bimodal: half of barcodes have >= 46% mt with low complexity, i.e. damaged cells. Library complexity is flat up to 15% and drops above 20% (`QC_mt_knee.tsv`).
2. **Library-specific cluster removed.** Atlas cluster C2: > 80% of its cells come from library BLA_CORT-Sal_9970, and its markers are dendritic transcripts. Any cluster with > 70% of cells from one library is flagged and removed automatically.
3. **Neuron-glia doublet subclusters removed.** Rule: glial marker robust z > 5. Subclusters with a weak label margin are named by their top markers rather than forced into a canonical label.
4. **Animal = unit of replication.** Pseudobulk limma-voom with quality weights; all four arms are fitted jointly.
5. **Primary DE scope = PFC.** The BLA CORT arm loses essentially all neurons to QC. Pooling regions with a composition covariate produced extrapolation artefacts, so pooling is reported as a sensitivity analysis only.
6. **Pathway score from limma camera.** Camera accounts for inter-gene correlation. fgsea is also reported, but gene-permutation p-values are anti-conservative.
7. **Rescue score corrected for regression to the mean.** Permutation null over CORT/CORT+Ket labellings.
8. **Gene sets from versioned Bioconductor annotation packages**, not msigdbr. msigdbr >= 10 downloads its database from Zenodo at run time.

## Reproducibility notes

* Seed `20240620` (config) + a fixed per-script offset; `BiocParallel::SerialParam` is registered globally and `OMP_NUM_THREADS=1`, so results do not depend on thread scheduling.
* Two complete runs of `run_all.sh` (steps 00-09 + report, about 12 min) on the same machine produced byte-identical Tables 4, 5, 6 and 8 (`cmp`). Table 7 was not compared. UMAP coordinates and Louvain labels can differ across BLAS or OS builds; downstream steps key on subtype labels, which are assigned by marker rules, not cluster numbers.
* `data/raw/md5sums.tsv` records checksums of every matrix used; `env/annotation_tarballs.md5` records the annotation tarballs.

## Main limitations

* n = 2 animals in Control and in CORT. No FDR-significant CORT gene was found in any subtype, so all rankings are relative and hypothesis-generating.
* Dissociated adult tissue causes IEG and mitochondrial artefacts and under-represents neurons (~24% of retained cells).
* Alignment is mm9 as deposited; GEO provides no processed data for a newer genome build.
