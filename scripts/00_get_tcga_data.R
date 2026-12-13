## 00_get_tcga_data.R
## Downloads the TCGA files used by 01_build_tcga.R into source_data/cbioportal/<study>/.
## Usage (from the repository root):   Rscript scripts/00_get_tcga_data.R
## Needs internet access to media.githubusercontent.com and www.cbioportal.org, and the jsonlite package.
## CGGA files must be downloaded by hand (see README).
dest <- file.path("source_data", "cbioportal")
lfs  <- "https://media.githubusercontent.com/media/cBioPortal/datahub/master/public"
files <- list(
  gbm_tcga_pan_can_atlas_2018 = c("data_clinical_sample.txt", "data_cna.txt", "data_mrna_seq_v2_rsem.txt"),
  lgg_tcga_pan_can_atlas_2018 = c("data_clinical_patient.txt", "data_clinical_sample.txt", "data_cna.txt", "data_mrna_seq_v2_rsem.txt"),
  lgggbm_tcga_pub             = c("data_clinical_patient.txt", "data_clinical_sample.txt")
)
options(timeout = 3600)
for (study in names(files)) {
  dir.create(file.path(dest, study), recursive = TRUE, showWarnings = FALSE)
  for (f in files[[study]]) {
    out <- file.path(dest, study, f)
    if (file.exists(out)) { message("exists, skipping: ", out); next }
    message("downloading ", study, "/", f)
    download.file(paste(lfs, study, f, sep = "/"), out, mode = "wb")
  }
}

## The GBM PanCanAtlas patient clinical file is not in the datahub repository (HTTP 404 in Dec 2026),
## so it is rebuilt from the cBioPortal web API as a plain tab-separated table with one row per patient.
build_patient_table <- function(records) {
  ids   <- sort(unique(records$patientId))
  attrs <- sort(unique(records$clinicalAttributeId))
  wide  <- matrix("", nrow = length(ids), ncol = length(attrs), dimnames = list(ids, attrs))
  wide[cbind(match(records$patientId, ids), match(records$clinicalAttributeId, attrs))] <- records$value
  data.frame(PATIENT_ID = ids, wide, check.names = FALSE, stringsAsFactors = FALSE)
}
gbm_pat <- file.path(dest, "gbm_tcga_pan_can_atlas_2018", "data_clinical_patient_from_api.tsv")
if (!file.exists(gbm_pat) && !file.exists(file.path(dirname(gbm_pat), "data_clinical_patient.txt"))) {
  message("building GBM patient clinical table from the cBioPortal API")
  url <- "https://www.cbioportal.org/api/studies/gbm_tcga_pan_can_atlas_2018/clinical-data?clinicalDataType=PATIENT&projection=SUMMARY&pageSize=10000000"
  rec <- jsonlite::fromJSON(url)
  write.table(build_patient_table(rec), gbm_pat, sep = "\t", quote = FALSE, row.names = FALSE, na = "")
}
message("Done. Now add the CGGA zip files to source_data/ and run: Rscript scripts/run_all.R")
