# 31_symbol_harmonisation_genetics.R — Secondary analysis. harmonise symbols of the genetic gene table and the
# atlas reference to current HGNC (unique alias -> symbol, org.Hs.eg.db) and report rescued genes.
suppressPackageStartupMessages({ library(data.table); library(org.Hs.eg.db) })
D <- paste0(Sys.getenv("AAA_AUDIT_ROOT","."),""); OUT <- file.path(D, "processed/genetics/phase2")
gs <- fread(file.path(D, "processed/genetics/gene_genetic_support.csv"))
ref <- fread(file.path(D, "processed/scrna/celltype_reference.csv")); rn <- ref[[1]]
cur <- keys(org.Hs.eg.db, "SYMBOL")
map_alias <- function(x) { nc <- unique(x[!x %in% cur]); al <- suppressMessages(AnnotationDbi::select(org.Hs.eg.db, keys = nc, keytype = "ALIAS", columns = "SYMBOL"))
  al <- al[!is.na(al$SYMBOL), ]; tb <- table(al$ALIAS); al <- al[al$ALIAS %in% names(tb)[tb == 1], ]; setNames(al$SYMBOL, al$ALIAS) }
# entrez-based mapping for genetic table (more reliable than alias)
eg <- suppressMessages(AnnotationDbi::select(org.Hs.eg.db, keys = as.character(gs$entrez[!is.na(gs$entrez)]), keytype = "ENTREZID", columns = "SYMBOL"))
gs[, symbol_entrez := eg$SYMBOL[match(as.character(entrez), eg$ENTREZID)]]
am <- map_alias(gs$symbol)
gs[, symbol_harmonised := fifelse(symbol %in% cur, symbol, fifelse(!is.na(symbol_entrez), symbol_entrez, fifelse(symbol %in% names(am), am[symbol], symbol)))]
ref_nc <- rn[!rn %in% cur]
out <- gs[, .(symbol, entrez, symbol_entrez, symbol_harmonised, support_tier, in_ref_raw = symbol %in% rn, in_ref_harmonised = symbol_harmonised %in% rn)]
fwrite(out, file.path(OUT, "genetic_symbol_harmonisation.csv"))
s <- out[, .(n = .N, changed = sum(symbol != symbol_harmonised), in_ref_raw = sum(in_ref_raw), in_ref_harm = sum(in_ref_harmonised)), by = .(tier = support_tier)]
print(s); cat("reference genes:", length(rn), " reference symbols not current HGNC:", length(ref_nc), "\n")
cat("rescued tiered genes:\n"); print(out[support_tier %in% c("intermediate", "strict") & !in_ref_raw & in_ref_harmonised])
cat("tiered genes still absent from reference:\n"); print(out[support_tier %in% c("intermediate", "strict") & !in_ref_harmonised, .(symbol, symbol_harmonised, support_tier)])
fwrite(data.table(ref_symbol_not_current = ref_nc), file.path(OUT, "reference_symbols_not_current.csv"))
