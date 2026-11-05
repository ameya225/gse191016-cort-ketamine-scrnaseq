# =============================================================================
# R/genesets.R - GO gene sets for mouse built offline from org.Mm.eg.db / GO.db
# (msigdbr >= v10 downloads its database from Zenodo at run time, which is not
# reproducible offline; Bioconductor annotation packages are versioned instead).
# GOALL = genes annotated to the term or to any descendant term.
# =============================================================================
get_go_sets <- function(ontology = "BP", min_size = 15, max_size = 500,
                        cache = sprintf("data/processed/go_%s_sets.rds", ontology)) {
  if (file.exists(cache)) return(readRDS(cache))
  suppressPackageStartupMessages({ library(AnnotationDbi); library(org.Mm.eg.db); library(GO.db) })
  m <- AnnotationDbi::select(org.Mm.eg.db, keys = AnnotationDbi::keys(org.Mm.eg.db, "GOALL"),
                             keytype = "GOALL", columns = c("SYMBOL", "ONTOLOGYALL"))
  m <- unique(m[m$ONTOLOGYALL == ontology & !is.na(m$SYMBOL), c("GOALL", "SYMBOL")])
  sets <- split(m$SYMBOL, m$GOALL)
  sz <- lengths(sets)
  sets <- sets[sz >= min_size & sz <= max_size]
  terms <- AnnotationDbi::select(GO.db, keys = names(sets), columns = "TERM", keytype = "GOID")
  attr(sets, "terms") <- setNames(terms$TERM, terms$GOID)
  attr(sets, "source") <- sprintf("org.Mm.eg.db %s / GO.db %s", packageVersion("org.Mm.eg.db"), packageVersion("GO.db"))
  saveRDS(sets, cache)
  sets
}

# Single GO term (any size) -> gene symbols (term + descendants)
get_go_term_genes <- function(goid) {
  suppressPackageStartupMessages({ library(AnnotationDbi); library(org.Mm.eg.db) })
  m <- AnnotationDbi::select(org.Mm.eg.db, keys = goid, keytype = "GOALL", columns = "SYMBOL")
  unique(na.omit(m$SYMBOL))
}
