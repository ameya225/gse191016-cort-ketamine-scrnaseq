#!/usr/bin/env bash
# CORT sub-population module: overall transcriptome, CORT read-outs, synaptic
# modules and PSD-95 (Dlg4) across all PFC populations.
# Requires the core pipeline outputs data/processed/02_atlas.rds and 03_neurons.rds
# and results/tables/Module_gene_sets.tsv (run_all.sh steps 00-05); they are
# rebuilt automatically if missing.
# Usage: conda activate freitas-r && bash run_cort_subpop.sh
set -euo pipefail
cd "$(dirname "$0")"
export LC_ALL=en_US.UTF-8 LANG=en_US.UTF-8 OMP_NUM_THREADS=1
mkdir -p logs
if [ ! -f data/processed/03_neurons.rds ] || [ ! -f results/tables/Module_gene_sets.tsv ]; then
  for s in 00_download_geo 01_qc 02_atlas 03_neurons 04_cort_vulnerability 05_synaptic; do
    echo "[$(date +%H:%M:%S)] (prerequisite) $s"; Rscript "scripts/$s.R" > "logs/$s.log" 2>&1
  done
fi
for s in 11_cort_overall 12_cort_modules 13_psd95 14_cort_summary; do
  echo "[$(date +%H:%M:%S)] $s"
  Rscript "scripts/$s.R" > "logs/$s.log" 2>&1 || { echo "FAILED: $s (see logs/$s.log)"; exit 1; }
done
Rscript -e 'rmarkdown::render("report/cort_subpop_report.Rmd", output_file = "CORT_subpopulations_report.html", quiet = TRUE)' > logs/15_cort_report.log 2>&1
Rscript -e 'source("R/utils.R"); writeLines(capture.output(sessionInfo()), "results/cort_subpop/sessionInfo.txt")'
echo "done -> report/CORT_subpopulations_report.html"
