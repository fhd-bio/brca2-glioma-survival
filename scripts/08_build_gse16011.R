## 08_build_gse16011.R
## Builds the second validation cohort (Gravendeel et al. 2009, GEO GSE16011; Erasmus MC, Rotterdam).
## Inputs (in <GSE16011 dir>):
##   GSE16011_series_matrix.txt.gz            - GEO series matrix: log2 expression of 17,527 genes on Affymetrix HG-U133 Plus 2.0
##                                              with an Entrez-gene custom CDF (platform GPL8542; probe set ids are "<Entrez ID>_at")
##   GlioVis_Gravendeel_pheno_<date>.txt      - per-sample clinical and molecular data (histology, grade, survival in months,
##                                              vital status, IDH1 status, 1p and 19q LOH, sex, age) from the GlioVis portal
## Outputs: <output_tsv> (one row per patient) and <GSE16011 dir>/gse16011_expression_symbols.tsv.gz (gene x sample, used by script 07)
## Usage: Rscript 08_build_gse16011.R <GSE16011 dir> <output_tsv>
suppressPackageStartupMessages({ library(data.table); library(org.Hs.eg.db); library(AnnotationDbi) })
args <- commandArgs(trailingOnly = TRUE); src <- args[1]; out <- args[2]
prolif_genes <- c("BIRC5","CCNB1","CDC20","NUF2","CEP55","NDC80","MKI67","PTTG1","RRM2","TYMS","UBE2C")

## ---- expression: Entrez probe sets -> gene symbols ----
mx <- readLines(gzfile(file.path(src, "GSE16011_series_matrix.txt.gz")))
b <- grep("^!series_matrix_table_begin", mx); e <- grep("^!series_matrix_table_end", mx)
ex <- fread(text = mx[(b + 1):(e - 1)], sep = "\t")
setnames(ex, 1, "probe"); ex[, entrez := sub("_at$", "", probe)]
sym <- suppressMessages(AnnotationDbi::select(org.Hs.eg.db, keys = unique(ex$entrez), keytype = "ENTREZID", columns = "SYMBOL"))
ex <- merge(ex, as.data.table(sym), by.x = "entrez", by.y = "ENTREZID")[!is.na(SYMBOL)][!duplicated(SYMBOL)]
m <- as.matrix(ex[, grep("^GSM", names(ex)), with = FALSE]); rownames(m) <- ex$SYMBOL
cat("Expression matrix:", nrow(m), "genes x", ncol(m), "samples; value range", round(range(m, na.rm = TRUE), 2), "\n")
fwrite(data.table(gene = rownames(m), m), file.path(src, "gse16011_expression_symbols.tsv.gz"), sep = "\t")

## ---- clinical ----
pf <- list.files(src, pattern = "^GlioVis_Gravendeel_pheno.*\\.txt$", full.names = TRUE)[1]
p <- fread(pf, na.strings = c("", "NA"))
for (v in names(p)) if (is.character(p[[v]])) set(p, j = v, value = trimws(p[[v]]))
d <- data.table(id = p$Sample, hist = p$Histology, grade_txt = p$Grade, idh = p$IDH1_status, loh1p = p$LOH_1p, loh19q = p$LOH_19q,
                sex = p$Gender, age = as.numeric(p$Age), os_months = as.numeric(p$survival), os_event = as.integer(p$status))
d[, grade_num := c(I = 1L, II = 2L, III = 3L, IV = 4L)[grade_txt]]
d[, codel := fifelse(loh1p == "YES" & loh19q == "YES", "codel",
             fifelse(loh1p %in% c("NO", "PARTIAL", "YES") & loh19q %in% c("NO", "PARTIAL", "YES"), "non-codel", NA_character_))]
## WHO CNS5 (2021) types from IDH1 status, 1p/19q LOH and histological grade, with the same rules as the CGGA cohort.
## IDH-mutant tumours with astrocytic histology (astrocytoma or glioblastoma) but no 1p/19q result are classed as astrocytoma,
## because whole-arm 1p/19q codeletion is restricted to oligodendroglioma; IDH-mutant oligodendroglial or mixed tumours
## without a 1p/19q result cannot be assigned.
d[, cns5 := NA_character_]
d[idh == "Mut" & codel == "codel", cns5 := "Oligodendroglioma, IDH-mut 1p/19q-codel"]
d[idh == "Mut" & codel == "non-codel", cns5 := "Astrocytoma, IDH-mut"]
d[idh == "Mut" & is.na(codel) & hist %in% c("Astrocytoma", "GBM"), cns5 := "Astrocytoma, IDH-mut"]
d[idh == "Wild_type" & grade_num == 4L, cns5 := "Glioblastoma, IDH-wt"]
d[idh == "Wild_type" & grade_num %in% 2:3, cns5 := "IDH-wt diffuse glioma, NEC"]
d[cns5 == "Oligodendroglioma, IDH-mut 1p/19q-codel" & grade_num == 4L, grade_num := 3L]   # CNS5: oligodendroglioma is grade 2 or 3

## ---- merge expression features ----
keep <- intersect(c("BRCA2", "BRCA1", "RAD51", prolif_genes), rownames(m))
stopifnot(all(c("BRCA2", "BRCA1", "RAD51", prolif_genes) %in% keep))
f <- data.table(id = colnames(m), t(m[keep, , drop = FALSE]))
d <- merge(d, f, by = "id")
z <- scale(as.matrix(d[, ..prolif_genes])); d[, prolif := rowMeans(z, na.rm = TRUE)]
d[, `:=`(cohort = "GSE16011", brca2 = BRCA2, brca1 = BRCA1, rad51 = RAD51, mki67 = MKI67, grade = grade_num, mgmt = NA_character_)]

## ---- patient flow ----
flow <- c(samples = nrow(d), non_tumour = d[hist == "Non-tumor", .N], pilocytic = d[hist == "Pilocytic Astrocytoma", .N])
d <- d[!hist %in% c("Non-tumor", "Pilocytic Astrocytoma")]
flow <- c(flow, diffuse_glioma = nrow(d), under18_or_no_age = d[is.na(age) | age < 18, .N])
d <- d[!is.na(age) & age >= 18]
flow <- c(flow, adults = nrow(d), no_idh = d[is.na(idh), .N], idh_but_unassignable = d[!is.na(idh) & is.na(cns5), .N])
print(table(d$hist, d$cns5, useNA = "ifany"))
d <- d[!is.na(cns5)]
flow <- c(flow, cns5_assigned = nrow(d), no_survival = d[is.na(os_months) | is.na(os_event) | os_months <= 0, .N])
d <- d[!is.na(os_months) & !is.na(os_event) & os_months > 0]
flow <- c(flow, analysed = nrow(d), deaths = sum(d$os_event))
print(flow)
fwrite(data.table(step = names(flow), n = flow), sub("\\.tsv$", "_flow.csv", out))
fwrite(d, out, sep = "\t", na = "NA"); cat("Wrote", out, "with", nrow(d), "patients\n")
