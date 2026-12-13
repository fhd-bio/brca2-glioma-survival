## 06_table1.R
## Cohort characteristics (Table 1) for the analysed patients of both cohorts.
## Usage: Rscript 06_table1.R <results_dir>
suppressPackageStartupMessages({ library(survival); library(data.table) })
res <- commandArgs(trailingOnly = TRUE)[1]
types <- c("Oligodendroglioma, IDH-mut 1p/19q-codel", "Astrocytoma, IDH-mut", "Glioblastoma, IDH-wt", "IDH-wt diffuse glioma, NEC")
npct <- function(x, n) sprintf("%d (%.0f%%)", x, 100 * x / n)
rows <- list()
for (lab in c("TCGA", "CGGA")) {
  d <- fread(file.path(res, paste0(tolower(lab), "_analysis_table.tsv")), na.strings = c("", "NA"))
  d <- d[!is.na(os_months) & os_months > 0 & !is.na(os_event) & !is.na(age) & !is.na(cns5) & !is.na(prolif)]
  n <- nrow(d)
  sx <- toupper(substr(as.character(d$sex), 1, 1))
  gr <- if ("cns5_grade" %in% names(d)) d$cns5_grade else d$grade_num
  mg <- tolower(as.character(d$mgmt))
  fu <- survfit(Surv(os_months, 1 - os_event) ~ 1, data = d)   # reverse Kaplan-Meier
  fu_med <- summary(fu)$table[c("median", "0.95LCL", "0.95UCL")]
  os <- survfit(Surv(os_months, os_event) ~ 1, data = d)
  r <- c(
    "Patients" = as.character(n),
    "Age, years, median (IQR)" = sprintf("%.0f (%.0f-%.0f)", median(d$age), quantile(d$age, .25), quantile(d$age, .75)),
    "Male sex" = npct(sum(sx == "M", na.rm = TRUE), n),
    setNames(sapply(types, function(t) npct(sum(d$cns5 == t), n)), paste0("  ", types)),
    "CNS WHO grade 2" = npct(sum(gr == 2, na.rm = TRUE), n),
    "CNS WHO grade 3" = npct(sum(gr == 3, na.rm = TRUE), n),
    "CNS WHO grade 4" = npct(sum(gr == 4, na.rm = TRUE), n),
    "CNS WHO grade unknown" = npct(sum(is.na(gr)), n),
    "MGMT promoter methylated" = npct(sum(grepl("^methyl", mg)), n),
    "MGMT promoter unmethylated" = npct(sum(grepl("^unmethyl", mg)), n),
    "MGMT status unknown" = npct(sum(!grepl("^(methyl|unmethyl)", mg)), n),
    "Deaths" = npct(sum(d$os_event), n),
    "Median follow-up, months (reverse KM)" = sprintf("%.1f", fu_med[1]),
    "Median overall survival, months" = sprintf("%.1f", summary(os)$table["median"])
  )
  rows[[lab]] <- r
}
t1 <- data.table(Characteristic = names(rows$TCGA), TCGA = unname(rows$TCGA), CGGA = unname(rows$CGGA[names(rows$TCGA)]))
fwrite(t1, file.path(res, "table1_cohort_characteristics.csv"))
print(t1)
