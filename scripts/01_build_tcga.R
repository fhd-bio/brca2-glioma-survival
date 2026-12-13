## 01_build_tcga.R
## Builds the TCGA adult diffuse glioma analysis table (one row per patient).
## Sources (cBioPortal datahub, downloaded unchanged into source_data/):
##   gbm_tcga_pan_can_atlas_2018, lgg_tcga_pan_can_atlas_2018  -> expression (PanCanAtlas EB++ RSEM, GBM and LGG
##       normalised together), survival endpoints (TCGA-CDR, Liu et al. 2018), age, sex, IDH/codel subtype,
##       GISTIC copy number (CDKN2A/B, EGFR)
##   lgggbm_tcga_pub (Ceccarelli et al. 2016) -> histological grade, TERT promoter, MGMT promoter, +7/-10, IDH/codel
## Usage: Rscript 01_build_tcga.R <extracted_source_dir> <output_tsv>
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly = TRUE)
src <- args[1]; out <- args[2]

rd <- function(...) { p <- file.path(src, ...); if (!file.exists(p)) stop("missing: ", p); fread(p, sep = "\t", header = TRUE, na.strings = c("", "NA", "[Not Available]", "[Unknown]", "[Not Evaluated]", "[Discrepancy]", "NaN")) }
rdc <- function(...) { p <- file.path(src, ...); x <- readLines(p); x <- x[!startsWith(x, "#")]; fread(text = x, sep = "\t", na.strings = c("", "NA", "[Not Available]", "[Unknown]", "[Not Evaluated]", "[Discrepancy]", "NaN")) }
pick <- function(dt, pattern) { n <- grep(pattern, names(dt), ignore.case = TRUE, value = TRUE); if (length(n)) n[1] else NA_character_ }

prolif_genes <- c("BIRC5","CCNB1","CDC20","NUF2","CEP55","NDC80","MKI67","PTTG1","RRM2","TYMS","UBE2C")  # PAM50 proliferation cluster (Nielsen 2010)
genes <- c("BRCA2", prolif_genes, "BRCA1", "RAD51")

one_study <- function(study, label) {
  pf <- if (file.exists(file.path(src, study, "data_clinical_patient.txt"))) "data_clinical_patient.txt" else "data_clinical_patient_from_api.tsv"
  pat <- rdc(study, pf)
  ex  <- rd(study, "data_mrna_seq_v2_rsem.txt")
  ex  <- ex[Hugo_Symbol %in% genes]; ex <- ex[!duplicated(Hugo_Symbol)]
  m <- as.matrix(ex[, -(1:2)]); rownames(m) <- ex$Hugo_Symbol
  m <- log2(pmax(m, 0) + 1)
  e <- data.table(sample = colnames(m), t(m))
  e <- e[substr(sample, 14, 15) == "01"]                    # primary tumours only
  e[, PATIENT_ID := substr(sample, 1, 12)]; e <- e[!duplicated(PATIENT_ID)]
  cna <- rd(study, "data_cna.txt"); cna <- cna[Hugo_Symbol %in% c("CDKN2A","CDKN2B","EGFR")]
  cm <- as.matrix(cna[, -(1:2)]); rownames(cm) <- cna$Hugo_Symbol
  cn <- data.table(sample = colnames(cm), cdkn2ab_hd = as.integer(apply(cm[c("CDKN2A","CDKN2B"), , drop = FALSE], 2, function(v) any(v == -2, na.rm = TRUE))),
                   egfr_amp = as.integer(cm["EGFR", ] == 2))
  cn[, PATIENT_ID := substr(sample, 1, 12)]; cn <- cn[substr(sample, 14, 15) == "01"][!duplicated(PATIENT_ID)]
  p <- pat[, .(PATIENT_ID, subtype_pancan = SUBTYPE, age = AGE, sex = SEX,
               os_status = OS_STATUS, os_months = OS_MONTHS, dss_status = DSS_STATUS, dss_months = DSS_MONTHS,
               pfs_status = PFS_STATUS, pfs_months = PFS_MONTHS, radiation = RADIATION_THERAPY)]
  x <- merge(e, p, by = "PATIENT_ID"); x <- merge(x, cn[, .(PATIENT_ID, cdkn2ab_hd, egfr_amp)], by = "PATIENT_ID", all.x = TRUE)
  x[, tcga_project := label]; x
}
tc <- rbind(one_study("gbm_tcga_pan_can_atlas_2018", "GBM"), one_study("lgg_tcga_pan_can_atlas_2018", "LGG"), fill = TRUE)

## Ceccarelli 2016 molecular annotations
cs <- rdc("lgggbm_tcga_pub", "data_clinical_sample.txt"); cp <- rdc("lgggbm_tcga_pub", "data_clinical_patient.txt")
cc <- merge(cs, cp, by = "PATIENT_ID", all.x = TRUE, suffixes = c("", ".pat"))
ce <- cc[, .(PATIENT_ID, idh_status = IDH_STATUS, idhcodel = IDH_CODEL_SUBTYPE, codel_status = IDH_1P19Q_SUBTYPE,
             grade = GRADE, tert = TERT_PROMOTER_STATUS, mgmt = MGMT_PROMOTER_STATUS, c7c10 = CHR_7_GAIN_CHR_10_LOSS,
             kps = KARNOFSKY_PERFORMANCE_SCORE, hist = HISTOLOGICAL_DIAGNOSIS, age_cecc = AGE, sex_cecc = SEX)]
ce <- ce[!duplicated(PATIENT_ID)]
d <- merge(tc, ce, by = "PATIENT_ID", all.x = TRUE)
cat("Age missing in PanCanAtlas file:", sum(is.na(d$age)), "- filled from Ceccarelli 2016 where available\n")
d[is.na(age), age := as.numeric(age_cecc)]
d[is.na(sex) | sex == "", sex := sex_cecc]

## ---- WHO CNS5 (2021) reclassification, adult-type diffuse gliomas ----
low <- function(v) tolower(as.character(v))
d[, idh := fifelse(grepl("idhmut", low(idhcodel)) | low(idh_status) == "mutant", "mut",
           fifelse(grepl("idhwt", low(idhcodel)) | low(idh_status) == "wt", "wt", NA_character_))]
d[is.na(idh), idh := fifelse(grepl("idhmut", low(subtype_pancan)), "mut", fifelse(grepl("idhwt", low(subtype_pancan)), "wt", NA_character_))]
d[, codel := fifelse(low(idhcodel) == "idhmut-codel" | low(codel_status) == "codel", 1L,
             fifelse(low(idhcodel) %in% c("idhmut-non-codel", "idhwt") | low(codel_status) == "non-codel", 0L, NA_integer_))]
d[is.na(codel), codel := fifelse(grepl("non-codel", low(subtype_pancan)), 0L, fifelse(grepl("codel", low(subtype_pancan)), 1L, NA_integer_))]
d[, grade_num := fifelse(grepl("4|iv", low(grade)), 4L, fifelse(grepl("3|iii", low(grade)), 3L, fifelse(grepl("2|ii", low(grade)), 2L, NA_integer_)))]
d[is.na(grade_num) & tcga_project == "GBM", grade_num := 4L]
d[, tert_mut := fifelse(low(tert) == "mutant", 1L, fifelse(low(tert) == "wt", 0L, NA_integer_))]
d[, gain7_loss10 := fifelse(grepl("^gain", low(c7c10)), 1L, fifelse(grepl("^no", low(c7c10)), 0L, NA_integer_))]
d[, cns5 := NA_character_]
d[idh == "mut" & codel == 1L, cns5 := "Oligodendroglioma, IDH-mut 1p/19q-codel"]
d[idh == "mut" & codel == 0L, cns5 := "Astrocytoma, IDH-mut"]
d[idh == "wt" & (grade_num == 4L | tert_mut == 1L | egfr_amp == 1L | gain7_loss10 == 1L), cns5 := "Glioblastoma, IDH-wt"]
d[idh == "wt" & is.na(cns5), cns5 := "IDH-wt diffuse glioma, NEC"]
d[, cns5_grade := fifelse(cns5 == "Astrocytoma, IDH-mut" & (grade_num == 4L | cdkn2ab_hd == 1L), 4L,
                  fifelse(cns5 == "Glioblastoma, IDH-wt", 4L, grade_num))]

## proliferation score: mean of per-gene z-scores
z <- scale(as.matrix(d[, ..prolif_genes])); d[, prolif := rowMeans(z, na.rm = TRUE)]
d[, `:=`(os_event = as.integer(grepl("^1", os_status)), cohort = "TCGA", id = PATIENT_ID,
         brca2 = BRCA2, brca1 = BRCA1, rad51 = RAD51, mki67 = MKI67, mgmt = fifelse(low(mgmt) == "methylated", "Methylated", fifelse(low(mgmt) == "unmethylated", "Unmethylated", NA_character_)),
         grade = cns5_grade)]
cat("\nTCGA patients with primary-tumour RNA-seq:", nrow(d), "\n"); print(table(d$tcga_project, d$cns5, useNA = "ifany"))
cat("Adults (>=18):", sum(d$age >= 18, na.rm = TRUE), "\n")
cat("Excluded: age missing", sum(is.na(d$age)), "| age < 18", sum(d$age < 18, na.rm = TRUE), "| CNS5 type unknown (IDH or 1p/19q missing)", sum(d$age >= 18 & is.na(d$cns5), na.rm = TRUE), "\n")
d <- d[age >= 18 & !is.na(cns5)]
fwrite(d, out, sep = "\t", na = "NA")
cat("Wrote", out, "with", nrow(d), "patients\n")
