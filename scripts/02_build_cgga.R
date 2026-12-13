## 02_build_cgga.R
## Builds the CGGA validation table from the mRNAseq_693 and mRNAseq_325 releases (Zhao et al. 2021).
## Usage: Rscript 02_build_cgga.R <dir with unzipped CGGA txt files> <output_tsv>
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly = TRUE); src <- args[1]; out <- args[2]
prolif_genes <- c("BIRC5","CCNB1","CDC20","NUF2","CEP55","NDC80","MKI67","PTTG1","RRM2","TYMS","UBE2C")
low <- function(v) tolower(as.character(v))
one <- function(tag) {
  ef <- list.files(src, pattern = paste0(tag, ".*RSEM-genes.*txt$"), full.names = TRUE)[1]
  cf <- list.files(src, pattern = paste0(tag, "_clinical.*txt$"), full.names = TRUE)[1]
  cl_raw <- gsub("\r", "\n", readChar(cf, file.info(cf)$size), fixed = TRUE)  # CGGA clinical files use old Mac (CR) line endings
  ex <- fread(ef); setnames(ex, 1, "gene"); ex <- ex[gene %in% c("BRCA2", "BRCA1", "RAD51", prolif_genes)][!duplicated(gene)]
  m <- log2(as.matrix(ex[, -1]) + 1); rownames(m) <- ex$gene
  e <- data.table(id = colnames(m), t(m))
  cl <- fread(text = cl_raw, sep = "\t"); setnames(cl, names(cl), gsub("[^A-Za-z0-9]+", "_", names(cl)))
  cat(tag, "clinical columns:", paste(names(cl), collapse = ", "), "\n")
  g <- function(p) { n <- grep(p, names(cl), ignore.case = TRUE, value = TRUE); if (length(n)) cl[[n[1]]] else NA }
  c2 <- data.table(id = g("CGGA_ID"), prs = g("PRS"), hist = g("Histology"), grade = g("^Grade"), sex = g("Gender"),
                   age = as.numeric(g("^Age")), os_days = as.numeric(g("^OS")), censor = as.numeric(g("Censor")),
                   idh = g("IDH"), codel = g("1p19q"), mgmt = g("MGMT"), radio = g("Radio"), chemo = g("Chemo"))
  x <- merge(e, c2, by = "id"); x[, cohort := paste0("CGGA_", tag)]; x
}
d <- rbind(one("693"), one("325"), fill = TRUE)
d <- d[grepl("primary", low(prs))]
d[, grade_num := fifelse(grepl("iv|4", low(grade)), 4L, fifelse(grepl("iii|3", low(grade)), 3L, fifelse(grepl("ii|2", low(grade)), 2L, NA_integer_)))]
d[, cns5 := NA_character_]
d[grepl("mut", low(idh)) & grepl("^codel", low(codel)), cns5 := "Oligodendroglioma, IDH-mut 1p/19q-codel"]
d[grepl("mut", low(idh)) & grepl("non", low(codel)), cns5 := "Astrocytoma, IDH-mut"]
d[grepl("wild", low(idh)) & grade_num == 4L, cns5 := "Glioblastoma, IDH-wt"]
d[grepl("wild", low(idh)) & grade_num %in% 2:3, cns5 := "IDH-wt diffuse glioma, NEC"]
z <- scale(as.matrix(d[, ..prolif_genes])); d[, prolif := rowMeans(z, na.rm = TRUE)]
d[, `:=`(os_months = os_days / 30.44, os_event = as.integer(censor == 1), brca2 = BRCA2, brca1 = BRCA1, rad51 = RAD51, mki67 = MKI67, grade = grade_num,
         mgmt = fifelse(grepl("^methyl", low(mgmt)), "Methylated", fifelse(grepl("^un", low(mgmt)), "Unmethylated", NA_character_)))]
print(table(d$cohort, d$cns5, useNA = "ifany"))
d <- d[age >= 18 & !is.na(cns5)]
fwrite(d, out, sep = "\t", na = "NA"); cat("Wrote", out, "with", nrow(d), "patients\n")
