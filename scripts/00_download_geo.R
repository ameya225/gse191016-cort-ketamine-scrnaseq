#!/usr/bin/env Rscript
# =============================================================================
# 00_download_geo.R
# Download every count matrix of GSE191016 from GEO and build the sample sheet
# directly from the GEO SOFT record (no hand-typed metadata).
#   Output: data/raw/<GSM>/{barcodes.tsv.gz,features.tsv.gz,matrix.mtx.gz}
#           data/raw/GSE191016_family.soft.gz, data/raw/md5sums.tsv,
#           data/raw/sample_sheet.tsv
# Base R only, so it can run before the analysis environment is built.
# Usage: Rscript scripts/00_download_geo.R  (from the project root)
# =============================================================================
options(timeout = 3600, stringsAsFactors = FALSE)
dir.create("data/raw", recursive = TRUE, showWarnings = FALSE)

gse <- "GSE191016"
soft_url <- sprintf("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE191nnn/%s/soft/%s_family.soft.gz", gse, gse)
soft_file <- file.path("data/raw", basename(soft_url))
if (!file.exists(soft_file)) download.file(soft_url, soft_file, mode = "wb")

# ---- parse SOFT ---------------------------------------------------------------
soft <- readLines(gzfile(soft_file), warn = FALSE)
starts <- grep("^\\^SAMPLE = ", soft)
ends <- c(starts[-1] - 1, length(soft))
get1 <- function(block, key) {
  x <- grep(paste0("^", key), block, value = TRUE)
  if (!length(x)) return(NA_character_)
  sub(paste0("^", key, "\\s*=\\s*"), "", x[1])
}
getchar <- function(block, field) {
  x <- sub("^!Sample_characteristics_ch1 = ", "",
           grep("^!Sample_characteristics_ch1 = ", block, value = TRUE))
  hit <- grep(paste0("^", field, ":"), x, value = TRUE)
  if (!length(hit)) return(NA_character_)
  trimws(sub(paste0("^", field, ":"), "", hit[1]))
}
samples <- do.call(rbind, lapply(seq_along(starts), function(i) {
  b <- soft[starts[i]:ends[i]]
  supp <- sub("^!Sample_supplementary_file_\\d+ = ", "",
              grep("^!Sample_supplementary_file_\\d+ = ", b, value = TRUE))
  data.frame(
    gsm = sub("^\\^SAMPLE = ", "", b[1]), title = get1(b, "!Sample_title"),
    source = get1(b, "!Sample_source_name_ch1"), tissue = getchar(b, "tissue"),
    treatment = getchar(b, "treatment"), strain = getchar(b, "strain"),
    age = getchar(b, "age"), instrument = get1(b, "!Sample_instrument_model"),
    sra = sub(".*term=", "", get1(b, "!Sample_relation = SRA")),
    supp_files = paste(supp, collapse = ";"))
}))
stopifnot(nrow(samples) == 20)

# #9901 (PFC) and #9901-2 (BLA) are the same animal.
samples$mouse_id <- sub("^.*#(\\d+).*$", "\\1", samples$title)
samples$region   <- samples$tissue
samples$group    <- c("BCD-Sal" = "Control", "CORT-Sal" = "CORT",
                      "CORT-Ket" = "CORT_Ket", "BCD-Ket" = "Ket")[samples$treatment]
samples$sample_id <- paste(samples$region, samples$treatment, samples$mouse_id, sep = "_")
stopifnot(!anyNA(samples$group), !anyDuplicated(samples$sample_id))
# Each mouse must contribute exactly one PFC and one BLA library with the same treatment
chk <- tapply(paste(samples$region, samples$treatment), samples$mouse_id, function(x) length(unique(sub("^\\S+ ", "", x))) == 1 && length(x) == 2)
stopifnot(all(chk))

# ---- download count matrices ------------------------------------------------
# PFC: CellRanger filtered_feature_bc_matrix tarball; BLA: three loose files
# (the raw_feature_bc_matrix tarballs are not downloaded - not used).
dl <- function(url, dest) {
  url <- sub("^ftp://", "https://", url)
  if (!file.exists(dest)) { message("downloading ", basename(dest)); download.file(url, dest, mode = "wb", quiet = TRUE) }
  dest
}
for (i in seq_len(nrow(samples))) {
  s <- samples[i, ]; od <- file.path("data/raw", s$gsm); dir.create(od, showWarnings = FALSE)
  urls <- strsplit(s$supp_files, ";")[[1]]
  filt_tar <- grep("filtered_feature_bc_matrix.tar.gz$", urls, value = TRUE)
  if (length(filt_tar)) {
    tf <- dl(filt_tar, file.path(od, basename(filt_tar)))
    if (!file.exists(file.path(od, "matrix.mtx.gz"))) {
      tmp <- file.path(od, "untar"); untar(tf, exdir = tmp)
      for (f in c("barcodes.tsv.gz", "features.tsv.gz", "matrix.mtx.gz")) {
        hit <- list.files(tmp, pattern = paste0("^", f, "$"), recursive = TRUE, full.names = TRUE)
        stopifnot(length(hit) == 1); file.copy(hit, file.path(od, f))
      }
      unlink(tmp, recursive = TRUE)
    }
  } else {
    for (f in c("barcodes.tsv.gz", "features.tsv.gz", "matrix.mtx.gz")) {
      u <- grep(paste0("_", f, "$"), urls, value = TRUE); stopifnot(length(u) == 1)
      dl(u, file.path(od, basename(u)))
      if (!file.exists(file.path(od, f))) file.copy(file.path(od, basename(u)), file.path(od, f))
    }
  }
}

mats <- list.files("data/raw", pattern = "^(barcodes|features|matrix)\\.(tsv|mtx)\\.gz$",
                   recursive = TRUE, full.names = TRUE)
md5 <- data.frame(file = mats, md5 = unname(tools::md5sum(mats)), bytes = file.size(mats))
write.table(md5, "data/raw/md5sums.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
samples$supp_files <- NULL
write.table(samples, "data/raw/sample_sheet.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
print(table(samples$region, samples$group))
message("00_download_geo.R done: ", nrow(samples), " samples, ", nrow(md5), " matrix files")
