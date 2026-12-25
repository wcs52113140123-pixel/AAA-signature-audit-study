# 01_preprocess_bulk.R — uniform preprocessing of human AAA bulk transcriptomes
# Output: processed/<GSE>.rds = list(expr = log2 gene x sample matrix, pheno = data.frame, info = list)
suppressPackageStartupMessages({
  library(GEOquery); library(limma); library(data.table); library(edgeR)
  library(AnnotationDbi); library(illuminaHumanv4.db); library(oligo)
})
Sys.setenv(R_THREADS = 1)
D   <- paste0(Sys.getenv("AAA_AUDIT_ROOT","."),"")
RAW <- file.path(D, "raw/geo"); OUT <- file.path(D, "processed"); dir.create(OUT, showWarnings = FALSE)
log_msg <- function(...) { m <- paste0(format(Sys.time(), "%H:%M:%S"), " ", ...); cat(m, "\n"); cat(m, "\n", file = file.path(D, "logs/preprocess.log"), append = TRUE) }
STEPS <- if (exists("STEPS")) STEPS else c("GSE57691","GSE47472","GSE98278","GSE205071","GSE7084","GSE183464","GSE269845","GSE202267","GSE165470","GSE232911")

collapse_genes <- function(mat, sym) {               # keep the probe with highest mean per gene
  sym <- as.character(sym)
  ok <- !is.na(sym) & sym != "" & !grepl("^LOC[0-9]|^---", sym)
  mat <- mat[ok, , drop = FALSE]; sym <- sym[ok]
  o <- order(rowMeans(mat, na.rm = TRUE), decreasing = TRUE)
  mat <- mat[o, , drop = FALSE]; sym <- sym[o]
  keep <- !duplicated(sym); m <- mat[keep, , drop = FALSE]; rownames(m) <- sym[keep]; m
}
pheno_of <- function(f) pData(getGEO(filename = f, getGPL = FALSE))
ilmn_sym <- function(ids) unname(mapIds(illuminaHumanv4.db, ids, "SYMBOL", "PROBEID", multiVals = "first"))
smx <- function(id) file.path(RAW, id, paste0(id, "_series_matrix.txt.gz"))
save_set <- function(id, expr, pheno, info) {
  stopifnot(identical(colnames(expr), pheno$sample))
  saveRDS(list(expr = expr, pheno = pheno, info = info), file.path(OUT, paste0(id, ".rds")))
  tb <- table(pheno$group)
  log_msg(id, ": ", nrow(expr), " genes x ", ncol(expr), " samples; groups = ", paste(names(tb), tb, sep = ":", collapse = ", "))
}
run <- function(id, f) if (id %in% STEPS) tryCatch(f(), error = function(e) log_msg(id, " FAILED: ", conditionMessage(e)))

## Illumina HT-12 v4, non-normalized + detection column -> neqc
## These GenomeStudio exports report the detection *score* (1 = detected); neqc needs p, so use 1 - score.
ilmn_neqc <- function(id, rawfile, title_rx) {
  p <- pheno_of(smx(id))
  x <- fread(file.path(RAW, id, rawfile), data.table = FALSE)
  sig <- grep("^Sample", names(x)); E <- as.matrix(x[, sig]); S <- as.matrix(x[, sig + 1])
  rownames(E) <- rownames(S) <- x[[1]]; colnames(E) <- colnames(S) <- sub("^Sample ", "", names(x)[sig])
  k <- sub(title_rx, "\\1", p$title); stopifnot(all(k %in% colnames(E)))
  E <- E[, k]; S <- S[, k]; colnames(E) <- colnames(S) <- p$geo_accession
  # neqc's detection-based background inference is degenerate for GSE47472 (probe-subset export),
  # so both raw Illumina sets use the same simpler route: log2(raw intensity) + quantile normalisation.
  m <- normalizeBetweenArrays(log2(pmax(E, 1)), method = "quantile")
  list(expr = collapse_genes(m, ilmn_sym(rownames(m))), p = p)
}
ilmn_matrix <- function(id) {
  g <- getGEO(filename = smx(id), getGPL = FALSE)
  m <- exprs(g); if (max(m, na.rm = TRUE) > 50) m <- log2(pmax(m, 1))
  m <- normalizeBetweenArrays(m, method = "quantile")
  list(expr = collapse_genes(m, ilmn_sym(rownames(m))), p = pData(g))
}

run("GSE57691", function() {
  r <- ilmn_neqc("GSE57691", "GSE57691_non-normalized_data.txt.gz", ".*Sample ([0-9]+)$"); p <- r$p
  ds <- sub("disease state: ", "", p$characteristics_ch1)
  ph <- data.frame(sample = p$geo_accession, cohort = "GSE57691",
    group = ifelse(grepl("AAA", ds), "AAA", ifelse(ds == "AOD", "AOD", "Control")), subgroup = ds,
    control_type = ifelse(ds == "control", "organ_donor", ifelse(ds == "AOD", "AOD", NA)),
    tissue = "full-thickness aortic wall", stringsAsFactors = FALSE)
  save_set("GSE57691", r$expr, ph, list(platform = "GPL10558", method = "non-normalized raw, log2 + quantile"))
})
run("GSE47472", function() {
  r <- ilmn_neqc("GSE47472", "GSE47472_Rawdata_GEO_AAA_Neck.txt.gz", ".*Sample ([0-9]+)\\)$"); p <- r$p
  isd <- grepl("donor", p$characteristics_ch1)
  ph <- data.frame(sample = p$geo_accession, cohort = "GSE47472", group = ifelse(isd, "Control", "AAA_neck"),
    subgroup = sub("tissue type: ", "", p$characteristics_ch1.1), control_type = ifelse(isd, "organ_donor", NA),
    tissue = "full-thickness aortic wall", stringsAsFactors = FALSE)
  save_set("GSE47472", r$expr, ph, list(platform = "GPL10558", method = "non-normalized raw, log2 + quantile"))
})
run("GSE98278", function() {
  r <- ilmn_matrix("GSE98278"); p <- r$p
  ph <- data.frame(sample = p$geo_accession, cohort = "GSE98278",
    group = ifelse(grepl("ruptured", p$characteristics_ch1.1), "rAAA", "eAAA"),
    subgroup = sub("diameter of aortic aneurysms: ", "", p$characteristics_ch1.2), control_type = NA,
    tissue = "infrarenal aneurysm wall", stringsAsFactors = FALSE)
  save_set("GSE98278", r$expr, ph, list(platform = "GPL10558", method = "series matrix, log2, quantile"))
})
run("GSE205071", function() {
  r <- ilmn_matrix("GSE205071"); p <- r$p
  ph <- data.frame(sample = p$geo_accession, cohort = "GSE205071", group = "AAA",
    subgroup = ifelse(grepl("high", p$description), "high_wall_stress", "low_wall_stress"), control_type = NA,
    tissue = "aneurysm wall", diameter_mm = as.numeric(gsub("aaa diameter: | mm", "", p$characteristics_ch1.2)),
    patient = sub("patient ([0-9_]+) .*", "\\1", p$title), stringsAsFactors = FALSE)
  save_set("GSE205071", r$expr, ph, list(platform = "GPL10558", method = "series matrix, log2, quantile"))
})
run("GSE7084", function() {
  g <- getGEO(filename = file.path(RAW, "GSE7084", "GSE7084-GPL2507_series_matrix.txt.gz"), getGPL = TRUE)
  m <- exprs(g); if (max(m, na.rm = TRUE) > 50) m <- log2(pmax(m, 1)); m <- normalizeBetweenArrays(m, method = "quantile")
  fd <- fData(g); symcol <- "GB_ACC -> org.Hs.eg.db REFSEQ"
  suppressPackageStartupMessages(library(org.Hs.eg.db))
  rs <- sub("\\..*", "", fd$GB_ACC); gsym <- unname(mapIds(org.Hs.eg.db, rs, "SYMBOL", "REFSEQ", multiVals = "first")); names(gsym) <- rownames(fd)
  p <- pData(g); isa <- grepl("Aneurysm", p$characteristics_ch1.1)
  ph <- data.frame(sample = p$geo_accession, cohort = "GSE7084", group = ifelse(isa, "AAA", "Control"),
    subgroup = NA, control_type = ifelse(isa, NA, "autopsy"), tissue = "abdominal aorta",
    sex = sub("Sex = ", "", p$characteristics_ch1.2), age = as.numeric(sub("Age \\(years\\) = ", "", p$characteristics_ch1.3)), stringsAsFactors = FALSE)
  save_set("GSE7084", collapse_genes(m, gsym[rownames(m)]), ph, list(platform = "GPL2507", method = "series matrix, log2, quantile", symbol_column = symcol))
})
run("GSE183464", function() {
  td <- tempfile(); dir.create(td); untar(file.path(RAW, "GSE183464", "GSE183464_RAW.tar"), exdir = td)
  fs <- list.files(td, full.names = TRUE)
  rd <- function(f) { con <- gzfile(f, encoding = "UTF-16LE"); x <- read.delim(con, check.names = FALSE); v <- x[[2]]; names(v) <- x[[1]]; tapply(v, names(v), max) }
  lst <- lapply(fs, rd); genes <- Reduce(intersect, lapply(lst, names)); fp <- sapply(lst, function(v) v[genes])
  colnames(fp) <- sub("_.*", "", basename(fs))
  p <- pheno_of(smx("GSE183464")); fp <- fp[, p$geo_accession]; isa <- grepl("aneurysm", p$source_name_ch1)
  ph <- data.frame(sample = p$geo_accession, cohort = "GSE183464", group = ifelse(isa, "AAA", "Control"), subgroup = NA,
    control_type = ifelse(isa, NA, "normal_abdominal_aorta"), tissue = "abdominal aorta",
    sex = sub("gender: ", "", p$characteristics_ch1), age = as.numeric(sub("age: ", "", p$characteristics_ch1.1)), stringsAsFactors = FALSE)
  save_set("GSE183464", log2(fp + 1), ph, list(platform = "GPL20301", method = "author FPKM, log2(FPKM+1)"))
})
run("GSE269845", function() {
  td <- tempfile(); dir.create(td); untar(file.path(RAW, "GSE269845", "GSE269845_RAW.tar"), exdir = td)
  fs <- list.files(td, full.names = TRUE, pattern = "xlsx$")
  rd <- function(f) { x <- readxl::read_excel(f); tapply(suppressWarnings(as.numeric(x$FPKM)), x$gene_id, sum, na.rm = TRUE) }
  lst <- lapply(fs, rd); genes <- Reduce(intersect, lapply(lst, names)); fp <- sapply(lst, function(v) v[genes])
  colnames(fp) <- sub("_.*", "", basename(fs))
  p <- pheno_of(smx("GSE269845")); fp <- fp[, p$geo_accession]; isa <- grepl("AAA", p$characteristics_ch1.1)
  ph <- data.frame(sample = p$geo_accession, cohort = "GSE269845",
    group = ifelse(!isa, "Control", ifelse(grepl("Thrombus", p$source_name_ch1), "AAA_thrombus", "AAA")),
    subgroup = p$title, control_type = ifelse(isa, NA, "control_aortic_wall_unspecified"), tissue = p$source_name_ch1, stringsAsFactors = FALSE)
  save_set("GSE269845", log2(fp + 1), ph, list(platform = "GPL24676", method = "author cufflinks FPKM, log2(FPKM+1)"))
})
run("GSE202267", function() {
  x <- fread(file.path(RAW, "GSE202267", "GSE202267_GEO_TAA_AAA_readcounts.csv.gz"), data.table = FALSE)
  cnt <- as.matrix(x[, -1]); rownames(cnt) <- x[[1]]; cnt <- rowsum(cnt, rownames(cnt))
  p <- pheno_of(smx("GSE202267"))
  colnames(cnt) <- p$geo_accession[match(colnames(cnt), p$description)]
  ds <- sub("disease state: ", "", p$characteristics_ch1.1)
  ph <- data.frame(sample = p$geo_accession, cohort = "GSE202267",
    group = ifelse(ds == "normal", "Control", ifelse(grepl("Abdominal", ds), "AAA", "TAA")), subgroup = ds,
    control_type = ifelse(ds == "normal", "normal_aorta_unspecified", NA), tissue = "aorta", stringsAsFactors = FALSE)
  cnt <- cnt[, ph$sample]
  dge <- calcNormFactors(DGEList(cnt)); keep <- filterByExpr(dge, group = ph$group)
  lc <- cpm(dge[keep, , keep.lib.sizes = FALSE], log = TRUE, prior.count = 1)
  save_set("GSE202267", lc, ph, list(platform = "GPL24676", method = "author read counts, TMM logCPM", libsize = colSums(cnt)))
})

affy_rma <- function(id, tarf) {
  td <- file.path(tempdir(), id); dir.create(td, showWarnings = FALSE); untar(file.path(RAW, id, tarf), exdir = td)
  cels <- list.files(td, pattern = "\\.CEL(\\.gz)?$", full.names = TRUE, ignore.case = TRUE)
  e <- exprs(rma(read.celfiles(cels), target = "core")); colnames(e) <- sub("_.*", "", colnames(e)); e
}
run("GSE165470", function() {
  e <- affy_rma("GSE165470", "GSE165470_RAW.tar")
  g <- getGEO(filename = smx("GSE165470"), getGPL = TRUE); fd <- fData(g)
  sym <- if ("gene_assignment" %in% names(fd)) trimws(sapply(strsplit(as.character(fd$gene_assignment), "//"), `[`, 2)) else
         as.character(fd[[grep("symbol", names(fd), ignore.case = TRUE, value = TRUE)[1]]])
  names(sym) <- rownames(fd); p <- pData(g); e <- e[, p$geo_accession]
  num <- function(x, k) as.numeric(sub(paste0(k, ": "), "", x))
  ph <- data.frame(sample = p$geo_accession, cohort = "GSE165470", group = "AAA", subgroup = p$title, control_type = NA, tissue = "AAA wall section",
    patient = sub("subject id: ", "", p$characteristics_ch1), strain = num(p$characteristics_ch1.3, "strain"),
    ilt_thickness = num(p$characteristics_ch1.4, "ilt thickness"), tawss = num(p$characteristics_ch1.5, "tawss"), stringsAsFactors = FALSE)
  save_set("GSE165470", collapse_genes(e, sym[rownames(e)]), ph, list(platform = "GPL23126", method = "oligo RMA core from CEL"))
})
run("GSE232911", function() {
  e <- affy_rma("GSE232911", "GSE232911_RAW.tar")
  am <- fread(file.path(RAW, "GSE232911", "GSE232911_Matrix.file.txt.gz"), select = c("ID", "Gene.Symbol"), data.table = FALSE)
  sym <- setNames(sub(";.*", "", am$Gene.Symbol), am$ID)
  p <- pheno_of(smx("GSE232911")); e <- e[, p$geo_accession]
  isa <- grepl("Abdominal aortic aneurysm", p$characteristics_ch1)
  ph <- data.frame(sample = p$geo_accession, cohort = "GSE232911", group = ifelse(isa, "AAA", "Control"),
    subgroup = paste(sub("tunica: ", "", p$characteristics_ch1.1), sub("thrombus: ", "", p$characteristics_ch1.2), sep = "|"),
    control_type = ifelse(isa, NA, "organ_donor"), tissue = sub("tunica: ", "", p$characteristics_ch1.1),
    patient = sub("^[0-9]+_([^_]+)_.*", "\\1", p$title), stringsAsFactors = FALSE)
  save_set("GSE232911", collapse_genes(e, sym[rownames(e)]), ph, list(platform = "GPL17586", method = "oligo RMA core from CEL"))
})
log_msg("DONE: ", paste(STEPS, collapse = ","))
