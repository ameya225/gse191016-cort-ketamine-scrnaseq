#!/usr/bin/env bash
# Re-run the complete GSE191016 analysis from raw GEO files.
# Usage:  conda activate freitas-r && bash run_all.sh      (from the project root)
set -euo pipefail
cd "$(dirname "$0")"
export LC_ALL=en_US.UTF-8 LANG=en_US.UTF-8 OMP_NUM_THREADS=1
mkdir -p logs data/raw data/processed results/figures results/tables
steps=(00_download_geo 01_qc 02_atlas 03_neurons 04_cort_vulnerability 05_synaptic 06_ketamine_rescue 07_pcp 08_prioritization 09_mechanistic)
for s in "${steps[@]}"; do
  echo "[$(date +%H:%M:%S)] $s"
  Rscript "scripts/$s.R" > "logs/$s.log" 2>&1 || { echo "FAILED: $s (see logs/$s.log)"; exit 1; }
done
echo "[$(date +%H:%M:%S)] report"
Rscript -e 'rmarkdown::render("report/report.Rmd", output_file = "GSE191016_report.html", quiet = TRUE)' > logs/10_report.log 2>&1
Rscript -e 'source("R/utils.R"); writeLines(capture.output(sessionInfo()), "env/sessionInfo.txt")'
echo "done -> report/GSE191016_report.html"
