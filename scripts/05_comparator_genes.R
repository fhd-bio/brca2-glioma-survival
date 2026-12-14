## 05_comparator_genes.R
## Repeats the key models for BRCA1 and RAD51 (homologous-recombination partners of BRCA2) and for the
## proliferation score itself, in every cohort.
## Usage: Rscript 05_comparator_genes.R <results_dir>
suppressPackageStartupMessages({ library(survival); library(ggplot2); library(data.table) })
res <- commandArgs(trailingOnly = TRUE)[1]
types <- c("Oligodendroglioma, IDH-mut 1p/19q-codel", "Astrocytoma, IDH-mut", "Glioblastoma, IDH-wt", "IDH-wt diffuse glioma, NEC")
genes <- c(BRCA2 = "brca2", BRCA1 = "brca1", RAD51 = "rad51")
cohort_labels <- c("TCGA", "CGGA", "GSE16011")   # discovery, then validation cohorts; a cohort is used when its table exists
cohorts <- cohort_labels[file.exists(file.path(res, paste0(tolower(cohort_labels), "_analysis_table.tsv")))]
out <- list(); cors <- list()
for (lab in cohorts) {
  d <- fread(file.path(res, paste0(tolower(lab), "_analysis_table.tsv")), na.strings = c("", "NA"))
  d <- d[!is.na(os_months) & os_months > 0 & !is.na(os_event) & !is.na(age) & !is.na(cns5) & !is.na(prolif)]
  d[, cns5 := relevel(factor(cns5, levels = types), ref = types[1])]
  d[, age10 := age / 10][, prolif_sd := as.numeric(scale(prolif))]
  strat <- if (length(unique(d$cohort)) > 1) " + strata(cohort)" else ""
  for (g in names(genes)) {
    d[, x_sd := as.numeric(scale(get(genes[[g]])))]
    cors[[length(cors) + 1]] <- data.table(cohort = lab, gene = g,
      rho_prolif = cor(d$x_sd, d$prolif, method = "spearman"), rho_brca2 = cor(d$x_sd, d$brca2, method = "spearman"))
    mods <- list("Unadjusted" = "x_sd", "+ age, CNS5 type" = "age10 + cns5 + x_sd",
                 "+ age, CNS5 type, proliferation" = "age10 + cns5 + prolif_sd + x_sd")
    for (m in names(mods)) for (sub in c("All diffuse gliomas", "Glioblastoma, IDH-wt", "Astrocytoma, IDH-mut")) {
      dd <- if (sub == "All diffuse gliomas") d else d[cns5 == sub]
      rhs <- if (sub == "All diffuse gliomas") mods[[m]] else sub("cns5 \\+ ", "", mods[[m]])
      fit <- coxph(as.formula(paste("Surv(os_months, os_event) ~", rhs, strat)), data = dd)
      s <- summary(fit)
      out[[length(out) + 1]] <- data.table(cohort = lab, gene = g, subgroup = sub, model = m, n = fit$n, deaths = fit$nevent,
        hr = s$conf.int["x_sd", 1], lo = s$conf.int["x_sd", 3], hi = s$conf.int["x_sd", 4], p = s$coefficients["x_sd", "Pr(>|z|)"])
    }
  }
  # proliferation score alone, for reference
  for (m in c("+ age, CNS5 type")) {
    fit <- coxph(as.formula(paste("Surv(os_months, os_event) ~ age10 + cns5 + prolif_sd", strat)), data = d); s <- summary(fit)
    out[[length(out) + 1]] <- data.table(cohort = lab, gene = "Proliferation score", subgroup = "All diffuse gliomas", model = m, n = fit$n,
      deaths = fit$nevent, hr = s$conf.int["prolif_sd", 1], lo = s$conf.int["prolif_sd", 3], hi = s$conf.int["prolif_sd", 4],
      p = s$coefficients["prolif_sd", "Pr(>|z|)"])
  }
}
tab <- rbindlist(out); cr <- rbindlist(cors)
tab[, `HR per SD (95% CI)` := sprintf("%.2f (%.2f-%.2f)", hr, lo, hi)]
tab[, p_fmt := ifelse(p < 0.001, "<0.001", sprintf("%.3f", p))]
fwrite(tab, file.path(res, "table_comparator_genes.csv")); fwrite(cr, file.path(res, "table_comparator_correlations.csv"))
print(cr[, .(cohort, gene, rho_prolif = round(rho_prolif, 2), rho_brca2 = round(rho_brca2, 2))])
print(tab[subgroup == "All diffuse gliomas" | model != "Unadjusted", .(cohort, gene, subgroup, model, deaths, `HR per SD (95% CI)`, p = p_fmt)], nrows = 200)

## figure: genes x model, all diffuse gliomas
pal <- c(TCGA = "#257de0", CGGA = "#f47230", GSE16011 = "#00b894")   # reference categorical slots 1-3
ink <- "#191919"; ink2 <- "#666666"
fp <- tab[subgroup == "All diffuse gliomas" & gene %in% names(genes)]
fp[, model := factor(model, levels = rev(c("Unadjusted", "+ age, CNS5 type", "+ age, CNS5 type, proliferation")))]
fp[, gene := factor(gene, levels = names(genes))][, cohort := factor(cohort, levels = rev(cohorts))]
f5 <- ggplot(fp, aes(hr, model, colour = cohort)) + geom_vline(xintercept = 1, colour = ink2, linewidth = 0.4) +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0, linewidth = 0.6, position = position_dodge(width = 0.5)) +
  geom_point(size = 2.2, position = position_dodge(width = 0.5)) + facet_wrap(~ gene, ncol = 1) +
  scale_x_log10(breaks = c(0.5, 0.75, 1, 1.5, 2, 3)) + scale_colour_manual(values = pal, breaks = cohorts) +
  labs(x = "Hazard ratio for death per 1 SD higher expression (log scale)", y = NULL,
       title = NULL) +
  theme_minimal(base_size = 10) + theme(panel.grid.minor = element_blank(), legend.position = "top", legend.title = element_blank(),
    strip.text = element_text(face = "bold", hjust = 0, colour = ink), plot.title = element_text(face = "bold", colour = ink, size = 10))
ggsave(file.path(res, "fig5_comparator_genes.png"), f5, width = 7.5, height = 3.5 + length(cohorts), dpi = 300, bg = "white")
