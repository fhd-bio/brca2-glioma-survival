## 03_models.R
## Survival models for BRCA2 expression in adult diffuse glioma.
## Input: an analysis table (one row per patient) with columns
##   id, cohort, os_months, os_event (1=dead), age, sex, cns5, grade,
##   brca2 (log2 expression), prolif (proliferation score), mki67 (log2)
## Usage: Rscript 03_models.R <analysis_table.tsv> <output_dir> <label>

suppressPackageStartupMessages({ library(survival); library(rms) })
args <- commandArgs(trailingOnly = TRUE)
d <- read.delim(args[1], stringsAsFactors = FALSE, na.strings = c("", "NA"))
out <- args[2]; lab <- args[3]
dir.create(out, showWarnings = FALSE, recursive = TRUE)
sink(file.path(out, paste0(lab, "_models.txt")), split = TRUE)

cat("==== Cohort:", lab, "====\n")
d <- subset(d, !is.na(os_months) & !is.na(os_event) & os_months > 0 & !is.na(brca2))
d$cns5 <- factor(d$cns5)
d$cns5 <- relevel(d$cns5, ref = levels(d$cns5)[grepl("Oligo", levels(d$cns5))][1])
d$brca2_sd  <- as.numeric(scale(d$brca2))
d$prolif_sd <- as.numeric(scale(d$prolif))
d$mki67_sd  <- as.numeric(scale(d$mki67))
d$age10 <- d$age / 10
cat("Patients:", nrow(d), " Deaths:", sum(d$os_event), "\n")
print(table(d$cns5, useNA = "ifany"))
cat("\nBRCA2 (log2) by CNS5 type:\n"); print(aggregate(brca2 ~ cns5, d, function(x) round(c(mean = mean(x), sd = sd(x), n = length(x)), 2)))
cat("\nSpearman BRCA2 vs proliferation score:", round(cor(d$brca2, d$prolif, method = "spearman", use = "complete"), 2),
    " vs MKI67:", round(cor(d$brca2, d$mki67, method = "spearman", use = "complete"), 2), "\n")

hr <- function(fit, term = "brca2_sd") {
  s <- summary(fit)$conf.int; p <- summary(fit)$coefficients[, "Pr(>|z|)", drop = FALSE][, 1]; names(p) <- rownames(summary(fit)$coefficients)
  sprintf("HR %.2f (95%% CI %.2f-%.2f), p = %.3g", s[term, 1], s[term, 3], s[term, 4], p[term])
}
strat <- if (length(unique(d$cohort)) > 1) " + strata(cohort)" else ""
f <- function(rhs) as.formula(paste("Surv(os_months, os_event) ~", rhs, strat))

cc <- subset(d, !is.na(age) & !is.na(cns5) & !is.na(prolif))
cat("\nComplete cases for adjusted models:", nrow(cc), " deaths:", sum(cc$os_event), "\n")
m_uni  <- coxph(f("brca2_sd"), data = cc)
m0     <- coxph(f("age10 + cns5"), data = cc)
m1     <- coxph(f("age10 + cns5 + brca2_sd"), data = cc)
m3     <- coxph(f("age10 + cns5 + prolif_sd"), data = cc)
m2     <- coxph(f("age10 + cns5 + prolif_sd + brca2_sd"), data = cc)
cat("\n[1] Unadjusted BRCA2 (per SD):            ", hr(m_uni), "\n")
cat("[2] Adjusted for age + CNS5 type:          ", hr(m1), "\n")
cat("[3] + proliferation score:                 ", hr(m2), "\n")
cat("    LR test, BRCA2 added to age+CNS5:       p =", signif(anova(m0, m1)[2, 4], 3), "\n")
cat("    LR test, BRCA2 added to age+CNS5+prolif: p =", signif(anova(m3, m2)[2, 4], 3), "\n")
cat("\nFull model [2]:\n"); print(summary(m1)$conf.int[, c(1, 3, 4)])
cat("\nFull model [3]:\n"); print(summary(m2)$conf.int[, c(1, 3, 4)])

cat("\nHarrell C-index (apparent):\n")
for (nm in c("m0", "m1", "m3", "m2")) {
  ci <- concordance(get(nm))
  cat(sprintf("  %-3s C = %.3f (SE %.3f)\n", nm, ci$concordance, sqrt(ci$var)))
}
cat("  m0 = age+CNS5; m1 = +BRCA2; m3 = age+CNS5+prolif; m2 = +prolif+BRCA2\n")

cat("\nProportional hazards check (model [2]):\n"); print(cox.zph(m1))
ms1 <- coxph(f("age10 + strata(cns5) + brca2_sd"), data = cc)
ms2 <- coxph(f("age10 + strata(cns5) + prolif_sd + brca2_sd"), data = cc)
cat("\nStratified by CNS5 type instead of adjusting (handles non-proportional hazards of type):\n")
cat("  age + strata(type):          ", hr(ms1), "\n")
cat("  age + strata(type) + prolif: ", hr(ms2), "\n")
lin <- coxph(f("age10 + cns5 + pspline(brca2_sd, df = 3)"), data = cc)
cat("\nNon-linearity check (penalised spline vs linear):\n"); print(anova(m1, lin))

cat("\n==== Within each CNS5 type (age-adjusted; + proliferation) ====\n")
for (t in levels(cc$cns5)) {
  s <- subset(cc, cns5 == t)
  if (sum(s$os_event) < 15) { cat(t, ": too few deaths (", sum(s$os_event), ")\n"); next }
  a <- coxph(f("age10 + brca2_sd"), data = s)
  b <- coxph(f("age10 + prolif_sd + brca2_sd"), data = s)
  cat(sprintf("%-40s n=%d deaths=%d | age-adj %s | +prolif %s\n", t, nrow(s), sum(s$os_event), hr(a), hr(b)))
}
mi <- coxph(f("age10 + cns5 * brca2_sd"), data = cc)
cat("Interaction BRCA2 x CNS5 type (LR test): p =", signif(anova(m1, mi)[2, 4], 3), "\n")

cat("\n==== IDH-mutant astrocytoma: fuller adjustment ====\n")
a <- subset(cc, cns5 == "Astrocytoma, IDH-mut" & !is.na(grade))
a$grade4 <- as.integer(a$grade == 4)
cat("n =", nrow(a), " deaths =", sum(a$os_event), " grade:", paste(names(table(a$grade)), table(a$grade), sep = "=", collapse = " "), "\n")
ma1 <- coxph(f("age10 + factor(grade) + brca2_sd"), data = a)
ma2 <- coxph(f("age10 + factor(grade) + prolif_sd + brca2_sd"), data = a)
cat("  age + CNS WHO grade:                ", hr(ma1), "\n")
cat("  age + CNS WHO grade + proliferation:", hr(ma2), "\n")
if (sum(!is.na(a$mgmt)) > 30) cat("  + MGMT status:                      ", hr(coxph(f("age10 + factor(grade) + prolif_sd + mgmt + brca2_sd"), data = subset(a, !is.na(mgmt)))), "\n")
lo <- subset(a, grade < 4)
cat("  grade 2-3 only (age + grade + prolif):", hr(coxph(f("age10 + factor(grade) + prolif_sd + brca2_sd"), data = lo)), " n =", nrow(lo), "deaths =", sum(lo$os_event), "\n")
print(cox.zph(ma2))

if ("grade" %in% names(cc) && any(!is.na(cc$grade))) {
  g <- subset(cc, !is.na(grade))
  mg0 <- coxph(f("age10 + cns5 + factor(grade)"), data = g)
  mg1 <- coxph(f("age10 + cns5 + factor(grade) + brca2_sd"), data = g)
  cat("\nSensitivity: + CNS WHO grade:", hr(mg1), " (n =", nrow(g), ")\n")
}
if ("mgmt" %in% names(cc) && sum(!is.na(cc$mgmt)) > 50) {
  g <- subset(cc, !is.na(mgmt))
  cat("Sensitivity: + MGMT promoter status:", hr(coxph(f("age10 + cns5 + mgmt + brca2_sd"), data = g)), " (n =", nrow(g), ")\n")
}
cat("Sensitivity: MKI67 instead of score:", hr(coxph(f("age10 + cns5 + mki67_sd + brca2_sd"), data = cc)), "\n")

## bootstrap optimism-corrected C-index (single cohort only)
if (strat == "") {
  set.seed(2026)
  dd <- datadist(cc[, c("age10", "cns5", "brca2_sd")]); options(datadist = "dd")
  fit0 <- cph(Surv(os_months, os_event) ~ age10 + cns5, data = cc, x = TRUE, y = TRUE, surv = TRUE)
  fit1 <- cph(Surv(os_months, os_event) ~ age10 + cns5 + brca2_sd, data = cc, x = TRUE, y = TRUE, surv = TRUE)
  v0 <- validate(fit0, B = 200); v1 <- validate(fit1, B = 200)
  c0 <- 0.5 + v0["Dxy", "index.corrected"] / 2; c1 <- 0.5 + v1["Dxy", "index.corrected"] / 2
  cat(sprintf("\nBootstrap optimism-corrected C (200 resamples): age+CNS5 = %.3f; + BRCA2 = %.3f; gain = %.3f\n", c0, c1, c1 - c0))
}
write.table(cc, file.path(out, paste0(lab, "_analysis_set.tsv")), sep = "\t", row.names = FALSE, quote = FALSE)
sink()
