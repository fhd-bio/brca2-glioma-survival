## run_all.R - reproduces every result in ../results from the files in ../source_data.
## Run from the project folder (the one that contains scripts/ and source_data/):   Rscript scripts/run_all.R
## Needs R >= 4.1 with packages: data.table, survival, rms, ggplot2, scales
## (install.packages(c("data.table", "survival", "rms", "ggplot2", "scales")))
src  <- "source_data"
res  <- "results"
cg   <- file.path(src, "cgga_unzipped")
dir.create(res, showWarnings = FALSE); dir.create(cg, showWarnings = FALSE)
for (z in list.files(src, pattern = "^CGGA.*\\.zip$", full.names = TRUE)) {
  inner <- grep("^__MACOSX", unzip(z, list = TRUE)$Name, invert = TRUE, value = TRUE)
  unzip(z, files = inner, exdir = cg, overwrite = TRUE)
}
run <- function(...) { cmd <- paste("Rscript", ...); cat("\n>>", cmd, "\n"); stopifnot(system(cmd) == 0) }
q <- function(x) shQuote(x)
run("scripts/01_build_tcga.R", q(file.path(src, "cbioportal")), q(file.path(res, "tcga_analysis_table.tsv")))
run("scripts/02_build_cgga.R", q(cg), q(file.path(res, "cgga_analysis_table.tsv")))
run("scripts/03_models.R", q(file.path(res, "tcga_analysis_table.tsv")), q(res), "TCGA")
run("scripts/03_models.R", q(file.path(res, "cgga_analysis_table.tsv")), q(res), "CGGA")
run("scripts/04_figures_tables.R", q(res))
run("scripts/05_comparator_genes.R", q(res))
run("scripts/06_table1.R", q(res))
