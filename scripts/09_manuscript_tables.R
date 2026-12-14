## 09_manuscript_tables.R
## Collects every number used in the manuscript tables into tidy CSV files (one row per cohort x model),
## with DerSimonian-Laird random-effects pooled estimates across cohorts, and draws the combined Figure 1.
## Usage: Rscript 09_manuscript_tables.R <results_dir>
suppressPackageStartupMessages({ library(survival); library(data.table); library(ggplot2); library(patchwork) })
res <- commandArgs(trailingOnly = TRUE)[1]
cohort_labels <- c("TCGA", "CGGA", "GSE16011")
cohorts <- cohort_labels[file.exists(file.path(res, paste0(cohort_labels, "_analysis_set.tsv")))]
types <- c("Oligodendroglioma, IDH-mut 1p/19q-codel", "Astrocytoma, IDH-mut", "Glioblastoma, IDH-wt", "IDH-wt diffuse glioma, NEC")
load_set <- function(lab) {
  d <- fread(file.path(res, paste0(lab, "_analysis_set.tsv")), na.strings = c("", "NA"))
  d[, cns5 := relevel(factor(cns5, levels = types), ref = types[1])]; d[, cohort_name := lab]; d
}
sets <- setNames(lapply(cohorts, load_set), cohorts)
fit <- function(d, rhs, term = "brca2_sd") {
  strat <- if (length(unique(d$cohort)) > 1) " + strata(cohort)" else ""
  if (sum(d$os_event) < 15) return(data.table(n = nrow(d), deaths = sum(d$os_event), hr = NA_real_, lo = NA_real_, hi = NA_real_, p = NA_real_))
  m <- coxph(as.formula(paste("Surv(os_months, os_event) ~", rhs, strat)), data = d); s <- summary(m)
  data.table(n = m$n, deaths = m$nevent, hr = s$conf.int[term, 1], lo = s$conf.int[term, 3], hi = s$conf.int[term, 4], p = s$coefficients[term, "Pr(>|z|)"])
}
pool <- function(hr, lo, hi) {
  ok <- !is.na(hr); hr <- hr[ok]; lo <- lo[ok]; hi <- hi[ok]
  if (length(hr) < 2) return(list(hr = NA_real_, lo = NA_real_, hi = NA_real_, p = NA_real_, I2 = NA_real_))
  y <- log(hr); se <- (log(hi) - log(lo)) / (2 * qnorm(0.975)); w <- 1 / se^2; k <- length(y)
  fe <- sum(w * y) / sum(w); Q <- sum(w * (y - fe)^2); tau2 <- max(0, (Q - (k - 1)) / (sum(w) - sum(w^2) / sum(w)))
  ws <- 1 / (se^2 + tau2); m <- sum(ws * y) / sum(ws); sm <- sqrt(1 / sum(ws))
  list(hr = exp(m), lo = exp(m - qnorm(0.975) * sm), hi = exp(m + qnorm(0.975) * sm), p = 2 * pnorm(-abs(m / sm)), I2 = if (Q > 0) max(0, (Q - (k - 1)) / Q) else 0)
}

## ---- Table 2: all patients ----
t2 <- list()
for (lab in cohorts) {
  d <- sets[[lab]]
  add <- function(section, model, r) t2[[length(t2) + 1]] <<- cbind(data.table(cohort = lab, section = section, model = model), r)
  add("Main models", "Unadjusted", fit(d, "brca2_sd"))
  add("Main models", "Age + CNS5 type", fit(d, "age10 + cns5 + brca2_sd"))
  add("Main models", "Age + CNS5 type + proliferation score", fit(d, "age10 + cns5 + prolif_sd + brca2_sd"))
  add("Reference", "Proliferation score, age + CNS5 type", fit(d, "age10 + cns5 + prolif_sd", "prolif_sd"))
  add("Sensitivity analyses", "Age, stratified by CNS5 type", fit(d, "age10 + strata(cns5) + brca2_sd"))
  add("Sensitivity analyses", "Age + proliferation score, stratified by CNS5 type", fit(d, "age10 + strata(cns5) + prolif_sd + brca2_sd"))
  g <- d[!is.na(grade)]; add("Sensitivity analyses", "Age + CNS5 type + CNS WHO grade", fit(g, "age10 + cns5 + factor(grade) + brca2_sd"))
  if (sum(!is.na(d$mgmt)) > 50) add("Sensitivity analyses", "Age + CNS5 type + MGMT status", fit(d[!is.na(mgmt)], "age10 + cns5 + mgmt + brca2_sd"))
  add("Sensitivity analyses", "Age + CNS5 type + MKI67 (in place of the score)", fit(d, "age10 + cns5 + mki67_sd + brca2_sd"))
}
t2 <- rbindlist(t2)
t2p <- t2[, c(list(n = sum(n), deaths = sum(deaths)), pool(hr, lo, hi)), by = .(section, model)][, cohort := "Pooled"]
t2 <- rbind(t2, t2p, fill = TRUE)
fwrite(t2, file.path(res, "ms_table2_brca2_all.csv"))

## C-index and likelihood-ratio tests
cx <- rbindlist(lapply(cohorts, function(lab) {
  d <- sets[[lab]]; strat <- if (length(unique(d$cohort)) > 1) " + strata(cohort)" else ""
  f <- function(rhs) coxph(as.formula(paste("Surv(os_months, os_event) ~", rhs, strat)), data = d)
  m0 <- f("age10 + cns5"); m1 <- f("age10 + cns5 + brca2_sd"); m3 <- f("age10 + cns5 + prolif_sd"); m2 <- f("age10 + cns5 + prolif_sd + brca2_sd")
  data.table(cohort = lab, c_age_cns5 = concordance(m0)$concordance, c_brca2 = concordance(m1)$concordance,
             c_prolif = concordance(m3)$concordance, c_prolif_brca2 = concordance(m2)$concordance,
             lr_p_brca2 = anova(m0, m1)[2, 4], lr_p_brca2_after_prolif = anova(m3, m2)[2, 4],
             rho_brca2_prolif = cor(d$brca2, d$prolif, method = "spearman"), rho_brca2_mki67 = cor(d$brca2, d$mki67, method = "spearman"))
}))
fwrite(cx, file.path(res, "ms_table2_discrimination.csv"))

## ---- Supplementary table: within CNS5 types ----
ts <- list()
for (lab in cohorts) {
  d <- sets[[lab]]
  add <- function(section, model, r) ts[[length(ts) + 1]] <<- cbind(data.table(cohort = lab, section = section, model = model), r)
  for (t in types) {
    s <- d[cns5 == t]
    add(t, "Age", fit(s, "age10 + brca2_sd")); add(t, "Age + proliferation score", fit(s, "age10 + prolif_sd + brca2_sd"))
    if (t == "Astrocytoma, IDH-mut") {
      a <- s[!is.na(grade)]
      add(t, "Age + grade", fit(a, "age10 + factor(grade) + brca2_sd"))
      add(t, "Age + grade + proliferation score", fit(a, "age10 + factor(grade) + prolif_sd + brca2_sd"))
      if (sum(!is.na(a$mgmt)) > 30) add(t, "Age + grade + proliferation score + MGMT", fit(a[!is.na(mgmt)], "age10 + factor(grade) + prolif_sd + mgmt + brca2_sd"))
      add(t, "Grade 2-3 only: age + grade + proliferation score", fit(a[grade < 4], "age10 + factor(grade) + prolif_sd + brca2_sd"))
    }
  }
  strat <- if (length(unique(d$cohort)) > 1) " + strata(cohort)" else ""
  m1 <- coxph(as.formula(paste("Surv(os_months, os_event) ~ age10 + cns5 + brca2_sd", strat)), data = d)
  mi <- coxph(as.formula(paste("Surv(os_months, os_event) ~ age10 + cns5 * brca2_sd", strat)), data = d)
  add("Heterogeneity", "BRCA2 x CNS5 type interaction (likelihood-ratio test)", data.table(n = nrow(d), deaths = sum(d$os_event), p = anova(m1, mi)[2, 4]))
}
ts <- rbindlist(ts, fill = TRUE)
tsp <- ts[section != "Heterogeneity", c(list(n = sum(n), deaths = sum(deaths)), pool(hr, lo, hi)), by = .(section, model)][, cohort := "Pooled"]
ts <- rbind(ts, tsp, fill = TRUE)
fwrite(ts, file.path(res, "ms_tableS_brca2_within_types.csv"))

## ---- comparator genes, pooled ----
cg <- fread(file.path(res, "table_comparator_genes.csv"))
cgp <- cg[, c(list(n = sum(n), deaths = sum(deaths)), pool(hr, lo, hi)), by = .(gene, subgroup, model)][, cohort := "Pooled"]
fwrite(rbind(cg[, .(cohort, gene, subgroup, model, n, deaths, hr, lo, hi, p)], cgp, fill = TRUE), file.path(res, "ms_tableS_comparators.csv"))

## ---- BRCA2 means by type ----
mn <- rbindlist(lapply(cohorts, function(lab) sets[[lab]][, .(cohort = lab, mean = mean(brca2), sd = sd(brca2), n = .N), by = cns5]))
fwrite(mn, file.path(res, "ms_brca2_by_type.csv"))
print(t2[, .(cohort, model, deaths, hr = round(hr, 2), lo = round(lo, 2), hi = round(hi, 2), p = signif(p, 2), I2 = round(I2, 2))], nrows = 200)
print(cx)

## ---- combined Figure 1: (A) BRCA2 by CNS5 type, (B) BRCA2 vs proliferation ----
pal <- c(TCGA = "#257de0", CGGA = "#f47230", GSE16011 = "#00b894"); ink <- "#191919"; ink2 <- "#666666"; grid <- "#e6e6e6"
short <- c("Oligo\nIDH-mut codel", "Astro\nIDH-mut", "GBM\nIDH-wt", "IDH-wt\nNEC")
all <- rbindlist(lapply(sets, function(d) d[, .(cohort_name, cns5, brca2, prolif)]))
all[, cohort_name := factor(cohort_name, levels = cohorts)][, type_short := factor(short[as.integer(cns5)], levels = short)]
th <- theme_minimal(base_size = 10) + theme(panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = grid, linewidth = 0.3),
  axis.text = element_text(colour = ink2), axis.title = element_text(colour = ink), strip.text = element_text(colour = ink, face = "bold", hjust = 0),
  plot.tag = element_text(face = "bold", size = 12))
fa <- ggplot(all, aes(type_short, brca2)) + geom_boxplot(outlier.shape = NA, width = 0.55, colour = ink2, fill = NA, linewidth = 0.4) +
  geom_jitter(aes(colour = cohort_name), width = 0.15, size = 0.6, alpha = 0.45, show.legend = FALSE) +
  facet_wrap(~ cohort_name, scales = "free_y") + scale_colour_manual(values = pal) + labs(x = NULL, y = "BRCA2 expression, log2") + th
rho <- all[, .(r = cor(brca2, prolif, method = "spearman")), by = cohort_name][, lab := sprintf("Spearman rho = %.2f", r)]
fb <- ggplot(all, aes(prolif, brca2)) + geom_point(aes(colour = cohort_name), size = 0.7, alpha = 0.5, show.legend = FALSE) +
  geom_smooth(method = "lm", se = FALSE, colour = ink, linewidth = 0.6, formula = y ~ x) +
  geom_label(data = rho, aes(x = Inf, y = -Inf, label = lab), hjust = 1.05, vjust = -0.4, size = 3, colour = ink, fill = "white", label.size = 0) +
  facet_wrap(~ cohort_name, scales = "free") + scale_colour_manual(values = pal) +
  labs(x = "Proliferation score (mean z-score of 11 cell-cycle genes)", y = "BRCA2 expression, log2") + th
f <- fa / fb + plot_annotation(tag_levels = "A")
ggsave(file.path(res, "ms_fig1_brca2_type_proliferation.png"), f, width = 3.6 * length(cohorts), height = 7.2, dpi = 300, bg = "white")
cat("Manuscript tables written to", res, "\n")

## ---- Supplementary Table S5: per-gene DNA-repair results ----
w <- fread(file.path(res, "table_dna_repair_genes_wide.csv"))
keep <- c("gene", grep("^(rho_prolif|hr_A|p_A|fdr_A|hr_B|lo_B|hi_B|p_B|fdr_B)_", names(w), value = TRUE),
          grep("_pooled$", names(w), value = TRUE), "rep_A", "rep_B", "rep_B_lenient"); keep <- unique(keep)
s5 <- w[, ..keep]
num <- names(s5)[sapply(s5, is.numeric)]
for (v in num) set(s5, j = v, value = signif(s5[[v]], 3))
setorder(s5, fdr_B_pooled)
fwrite(s5, file.path(res, "Supplementary_Table_S5_DNA_repair_genes.csv"))
