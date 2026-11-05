# =============================================================================
# R/utils.R - shared helpers sourced by every script in scripts/
# =============================================================================
# Project-local library: holds GenomeInfoDbData (a Bioconductor data package whose
# conda post-link download can fail). Installed by env/setup_env.sh.
if (dir.exists("env/Rlib")) .libPaths(c(normalizePath("env/Rlib"), .libPaths()))
Sys.setenv(OMP_NUM_THREADS = "1")   # deterministic BLAS / irlba
suppressPackageStartupMessages({
  library(yaml); library(Matrix); library(dplyr); library(tidyr)
  library(ggplot2); library(patchwork); library(data.table)
})
BiocParallel::register(BiocParallel::SerialParam(), default = TRUE)   # no sockets; deterministic

CFG <- yaml::read_yaml("config/config.yaml")

set_seed <- function(offset = 0) set.seed(CFG$seed + offset)

# Fixed colours so every figure uses the same palette for the same factor level
GROUP_COLS  <- c(Control = "#4D4D4D", CORT = "#D6604D", CORT_Ket = "#4393C3", Ket = "#92C5DE")
REGION_COLS <- c(PFC = "#1B9E77", BLA = "#7570B3")
GROUP_LABS  <- c(Control = "Vehicle + saline", CORT = "CORT + saline",
                 CORT_Ket = "CORT + ketamine", Ket = "Vehicle + ketamine")

theme_pub <- function(base = 9) {
  theme_classic(base_size = base) +
    theme(axis.text = element_text(colour = "black", size = base - 1),
          strip.background = element_blank(),
          strip.text = element_text(face = "bold", size = base),
          plot.title = element_text(face = "bold", size = base + 1),
          plot.tag = element_text(face = "bold", size = base + 3),
          legend.key.size = unit(0.35, "cm"))
}

# Save every figure as both SVG and 300-dpi PNG
save_fig <- function(p, name, w, h) {
  f <- file.path("results/figures", name)
  ggsave(paste0(f, ".png"), plot = p, width = w, height = h, dpi = 300, bg = "white")
  ggsave(paste0(f, ".svg"), plot = p, width = w, height = h, bg = "white")
  invisible(f)
}
save_tab <- function(df, name) {
  fwrite(as.data.frame(df), file.path("results/tables", paste0(name, ".tsv")), sep = "\t")
}
log_msg <- function(...) message(format(Sys.time(), "[%H:%M:%S] "), ...)

# min-max scale to [0,1]; constant vectors -> 0.5
mm <- function(x) { r <- range(x, na.rm = TRUE); if (diff(r) == 0) return(rep(0.5, length(x))); (x - r[1]) / diff(r) }

# Sum counts per (subtype x sample); returns list(counts, meta)
pseudobulk <- function(counts, cell_meta, by = c("subtype", "sample_id")) {
  key <- do.call(paste, c(cell_meta[, by, drop = FALSE], sep = "||"))
  f <- factor(key)
  mm_ <- sparseMatrix(i = seq_along(f), j = as.integer(f), x = 1,
                      dims = c(length(f), nlevels(f)), dimnames = list(NULL, levels(f)))
  pb <- counts %*% mm_
  meta <- data.frame(key = levels(f), n_cells = as.vector(table(f)[levels(f)]))
  parts <- do.call(rbind, strsplit(meta$key, "||", fixed = TRUE))
  for (k in seq_along(by)) meta[[by[k]]] <- parts[, k]
  list(counts = pb, meta = meta)
}
