## 04_figures_tables.R
## Figures and the main results table for all cohorts, with random-effects pooled estimates.
## Usage: Rscript 04_figures_tables.R <results_dir>   (expects <COHORT>_analysis_set.tsv files from 03_models.R)
suppressPackageStartupMessages({ library(survival); library(ggplot2); library(data.table) })
res <- commandArgs(trailingOnly = TRUE)[1]
cohort_labels <- c("TCGA", "CGGA", "GSE16011")   # discovery, then validation cohorts; a cohort is used when its table exists
cohorts <- cohort_labels[file.exists(file.path(res, paste0(cohort_labels, "_analysis_set.tsv")))]
pal <- c(TCGA = "#257de0", CGGA = "#f47230", GSE16011 = "#00b894")   # reference categorical slots 1-3
ink <- "#191919"; ink2 <- "#666666"; grid <- "#e6e6e6"
theme_pub <- theme_minimal(base_size = 10) +
  theme(panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = grid, linewidth = 0.3),
        axis.text = element_text(colour = ink2), axis.title = element_text(colour = ink),
        strip.text = element_text(colour = ink, face = "bold", hjust = 0), plot.title = element_text(colour = ink, face = "bold"),
        legend.position = "top", legend.title = element_blank())
types <- c("Oligodendroglioma, IDH-mut 1p/19q-codel", "Astrocytoma, IDH-mut", "Glioblastoma, IDH-wt", "IDH-wt diffuse glioma, NEC")
short <- c("Oligodendroglioma\nIDH-mut, codel", "Astrocytoma\nIDH-mut", "Glioblastoma\nIDH-wt", "IDH-wt glioma\nNEC")

load_set <- function(lab) {
  d <- fread(file.path(res, paste0(lab, "_analysis_set.tsv")), na.strings = c("", "NA"))
  d[, cohort_name := lab]; d[, cns5 := factor(cns5, levels = types)]; d[, type_short := factor(short[as.integer(cns5)], levels = short)]; d
}
all <- rbindlist(lapply(cohorts, load_set), fill = TRUE)
all[, cohort_name := factor(cohort_name, levels = cohorts)]
nc <- length(cohorts)

## ---------- Table: hazard ratios per SD of BRCA2 ----------
fit_hr <- function(d, rhs, lab, model) {
  strat <- if (length(unique(d$cohort)) > 1) " + strata(cohort)" else ""
  m <- coxph(as.formula(paste("Surv(os_months, os_event) ~", rhs, strat)), data = d)
  s <- summary(m); i <- "brca2_sd"
  data.table(cohort = lab, model = model, n = m$n, deaths = m$nevent,
             hr = s$conf.int[i, 1], lo = s$conf.int[i, 3], hi = s$conf.int[i, 4], p = s$coefficients[i, "Pr(>|z|)"])
}
rows <- list()
for (lab in cohorts) {
  d <- all[cohort_name == lab]
  rows[[length(rows) + 1]] <- fit_hr(d, "brca2_sd", lab, "All gliomas: unadjusted")
  rows[[length(rows) + 1]] <- fit_hr(d, "age10 + cns5 + brca2_sd", lab, "All gliomas: + age, CNS5 type")
  rows[[length(rows) + 1]] <- fit_hr(d, "age10 + cns5 + prolif_sd + brca2_sd", lab, "All gliomas: + age, CNS5 type, proliferation")
  for (t in types[1:3]) {
    s <- d[cns5 == t]
    rows[[length(rows) + 1]] <- fit_hr(s, "age10 + brca2_sd", lab, paste0(t, ": + age"))
    rows[[length(rows) + 1]] <- fit_hr(s, "age10 + prolif_sd + brca2_sd", lab, paste0(t, ": + age, proliferation"))
  }
  a <- d[cns5 == "Astrocytoma, IDH-mut" & !is.na(grade)]
  rows[[length(rows) + 1]] <- fit_hr(a, "age10 + factor(grade) + prolif_sd + brca2_sd", lab, "Astrocytoma, IDH-mut: + age, grade, proliferation")
}
tab <- rbindlist(rows)
## DerSimonian-Laird random-effects pooling of the per-cohort log hazard ratios
pool <- function(hr, lo, hi) {
  y <- log(hr); se <- (log(hi) - log(lo)) / (2 * qnorm(0.975)); w <- 1 / se^2; k <- length(y)
  fe <- sum(w * y) / sum(w); Q <- sum(w * (y - fe)^2)
  tau2 <- if (k > 1) max(0, (Q - (k - 1)) / (sum(w) - sum(w^2) / sum(w))) else 0
  ws <- 1 / (se^2 + tau2); m <- sum(ws * y) / sum(ws); sm <- sqrt(1 / sum(ws))
  list(hr = exp(m), lo = exp(m - qnorm(0.975) * sm), hi = exp(m + qnorm(0.975) * sm), p = 2 * pnorm(-abs(m / sm)),
       I2 = if (k > 1 && Q > 0) max(0, (Q - (k - 1)) / Q) else 0)
}
if (nc > 1) {
  pooled <- tab[, c(list(n = sum(n), deaths = sum(deaths)), pool(hr, lo, hi)), by = model][, cohort := "Pooled"]
  fwrite(pooled, file.path(res, "table_brca2_pooled.csv"))
  cat("\nRandom-effects pooled HR per SD of BRCA2:\n"); print(pooled[, .(model, deaths, hr = round(hr, 2), lo = round(lo, 2), hi = round(hi, 2), p = signif(p, 2), I2 = round(I2, 2))])
}
tab[, `HR per SD (95% CI)` := sprintf("%.2f (%.2f-%.2f)", hr, lo, hi)][, p_fmt := ifelse(p < 0.001, formatC(p, format = "e", digits = 1), sprintf("%.3f", p))]
fwrite(tab, file.path(res, "table_brca2_hazard_ratios.csv"))
print(tab[, .(cohort, model, n, deaths, `HR per SD (95% CI)`, p = p_fmt)])

## ---------- Figure 1: BRCA2 by CNS5 type ----------
f1 <- ggplot(all, aes(type_short, brca2)) +
  geom_boxplot(outlier.shape = NA, width = 0.55, colour = ink2, fill = NA, linewidth = 0.4) +
  geom_jitter(aes(colour = cohort_name), width = 0.15, size = 0.7, alpha = 0.45, show.legend = FALSE) +
  facet_wrap(~ cohort_name, scales = "free_y") + scale_colour_manual(values = pal) +
  labs(x = NULL, y = "BRCA2 expression, log2") + theme_pub
ggsave(file.path(res, "fig1_brca2_by_cns5_type.png"), f1, width = 4 * nc, height = 3.8, dpi = 300, bg = "white")

## ---------- Figure 2: BRCA2 vs proliferation ----------
rho <- all[, .(r = cor(brca2, prolif, method = "spearman")), by = cohort_name]
rho[, lab := sprintf("Spearman rho = %.2f", r)]
f2 <- ggplot(all, aes(prolif, brca2)) + geom_point(aes(colour = cohort_name), size = 0.8, alpha = 0.5, show.legend = FALSE) +
  geom_smooth(method = "lm", se = FALSE, colour = ink, linewidth = 0.6, formula = y ~ x) +
  geom_label(data = rho, aes(x = Inf, y = -Inf, label = lab), hjust = 1.05, vjust = -0.4, size = 3.2, colour = ink, fill = "white", label.size = 0) +
  facet_wrap(~ cohort_name, scales = "free") + scale_colour_manual(values = pal) +
  labs(x = "Proliferation score (mean z-score of 11 cell-cycle genes)", y = "BRCA2 expression, log2",
       title = NULL) + theme_pub
ggsave(file.path(res, "fig2_brca2_vs_proliferation.png"), f2, width = 3.5 * nc, height = 3.6, dpi = 300, bg = "white")

## ---------- Figure 3: forest plot ----------
fp <- copy(tab)
if (nc > 1) fp <- rbind(fp, pooled[, .(cohort, model, hr, lo, hi)], fill = TRUE)
fp[, group := sub(":.*", "", model)][, adj := sub(".*: ", "", model)]
fp[, row := factor(paste(group, adj, sep = " | "), levels = rev(unique(paste(group, adj, sep = " | "))))]
fp[, cohort := factor(cohort, levels = rev(c(cohorts, if (nc > 1) "Pooled")))]
f3 <- ggplot(fp, aes(hr, row, colour = cohort, group = cohort)) +
  geom_vline(xintercept = 1, colour = ink2, linewidth = 0.4) +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0, linewidth = 0.6, position = position_dodge(width = 0.6)) +
  geom_point(aes(shape = cohort), size = 2.4, position = position_dodge(width = 0.6), show.legend = FALSE) +
  scale_shape_manual(values = c(setNames(rep(16, nc), cohorts), Pooled = 18)) +
  scale_x_log10(breaks = c(0.25, 0.5, 1, 2, 4, 8)) + scale_colour_manual(values = c(pal, Pooled = ink), breaks = c(cohorts, if (nc > 1) "Pooled")) +
  labs(x = "Hazard ratio for death per 1 SD higher BRCA2 (log scale)", y = NULL,
       title = NULL) + theme_pub
ggsave(file.path(res, "fig3_forest_plot.png"), f3, width = 8.5, height = 4 + 1.2 * nc, dpi = 300, bg = "white")

## ---------- Figure 4: Kaplan-Meier by median BRCA2 within type ----------
km <- list()
for (lab in cohorts) for (t in c("All", types[1:3])) {
  d <- if (t == "All") all[cohort_name == lab] else all[cohort_name == lab & cns5 == t]
  d[, grp := ifelse(brca2 > median(brca2), "High BRCA2", "Low BRCA2")]
  sf <- survfit(Surv(os_months, os_event) ~ grp, data = d)
  lr <- survdiff(Surv(os_months, os_event) ~ grp, data = d)
  pv <- 1 - pchisq(lr$chisq, 1)
  s <- data.table(time = sf$time, surv = sf$surv, grp = rep(sub("grp=", "", names(sf$strata)), sf$strata))
  s <- rbind(data.table(time = 0, surv = 1, grp = unique(s$grp)), s)
  s[, `:=`(cohort = lab, panel = if (t == "All") "All diffuse gliomas" else short[match(t, types)],
           p = ifelse(pv < 0.0001, "log-rank p < 0.0001", ifelse(pv < 0.001, sprintf("log-rank p = %.4f", pv), sprintf("log-rank p = %.2f", pv))))]
  km[[length(km) + 1]] <- s
}
km <- rbindlist(km); km[, panel := factor(panel, levels = c("All diffuse gliomas", short[1:3]))]; km[, cohort := factor(cohort, levels = cohorts)]
lbl <- unique(km[, .(cohort, panel, p)])
# p-value label: top-right, except oligodendroglioma (curves stay high) where it goes bottom-left
lbl[, top := !grepl("Oligo", panel)][, `:=`(lx = ifelse(top, Inf, -Inf), ly = ifelse(top, Inf, -Inf), hj = ifelse(top, 1.03, -0.03), vj = ifelse(top, 1.2, -0.3))]
f4 <- ggplot(km, aes(time, surv, colour = grp)) + geom_step(linewidth = 0.6) +
  geom_label(data = lbl, aes(x = lx, y = ly, label = p, hjust = hj, vjust = vj), inherit.aes = FALSE, size = 2.8, colour = ink, fill = "white", label.size = 0, alpha = 0.9) +
  facet_grid(cohort ~ panel) + coord_cartesian(xlim = c(0, 120)) +
  scale_colour_manual(values = c("Low BRCA2" = "#257de0", "High BRCA2" = "#f47230"), breaks = c("Low BRCA2", "High BRCA2")) +
  scale_y_continuous(labels = scales::percent) +
  labs(x = "Months from diagnosis", y = "Overall survival") + theme_pub
ggsave(file.path(res, "fig4_km_by_type.png"), f4, width = 10, height = 2.6 * nc, dpi = 300, bg = "white")
cat("Figures written to", res, "\n")
