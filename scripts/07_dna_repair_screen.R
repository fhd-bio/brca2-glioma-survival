## 07_dna_repair_screen.R
## Extends the BRCA2 analysis to every DNA-repair gene: which genes, if any, stay associated with overall
## survival after adjustment for age, CNS5 type and the proliferation score, in every cohort?
## Gene set: Gene Ontology "DNA repair" (GO:0006281, including child terms), non-electronic (non-IEA)
## annotations from org.Hs.eg.db. The 11 proliferation-score genes are removed from the set.
## Usage: Rscript 07_dna_repair_screen.R <source_data_dir> <results_dir>
suppressPackageStartupMessages({ library(data.table); library(survival); library(ggplot2); library(ggrepel)
  library(org.Hs.eg.db); library(AnnotationDbi) })
args <- commandArgs(trailingOnly = TRUE); src <- args[1]; res <- args[2]
prolif_genes <- c("BIRC5","CCNB1","CDC20","NUF2","CEP55","NDC80","MKI67","PTTG1","RRM2","TYMS","UBE2C")
types <- c("Oligodendroglioma, IDH-mut 1p/19q-codel", "Astrocytoma, IDH-mut", "Glioblastoma, IDH-wt", "IDH-wt diffuse glioma, NEC")

## ---- gene set ----
go <- suppressMessages(AnnotationDbi::select(org.Hs.eg.db, keys = "GO:0006281", keytype = "GOALL", columns = c("SYMBOL", "EVIDENCEALL")))
go <- go[go$EVIDENCEALL != "IEA", ]
sub_terms <- c(HR = "GO:0000724", NHEJ = "GO:0006303", BER = "GO:0006284", NER = "GO:0006289", MMR = "GO:0006298",
               ICL = "GO:0036297", TLS = "GO:0019985")
sub_genes <- lapply(sub_terms, function(t) { x <- suppressMessages(AnnotationDbi::select(org.Hs.eg.db, keys = t, keytype = "GOALL", columns = c("SYMBOL", "EVIDENCEALL")))
  unique(x$SYMBOL[x$EVIDENCEALL != "IEA"]) })
repair <- setdiff(unique(go$SYMBOL), prolif_genes)
cat("GO:0006281 DNA repair genes (non-IEA, excluding proliferation-score genes):", length(repair), "\n")

## ---- cohorts ----
load_cohort <- function(lab) {
  d <- fread(file.path(res, paste0(tolower(lab), "_analysis_table.tsv")), na.strings = c("", "NA"))
  d <- d[!is.na(os_months) & os_months > 0 & !is.na(os_event) & !is.na(age) & !is.na(cns5) & !is.na(prolif)]
  d[, cns5 := relevel(factor(cns5, levels = types), ref = types[1])][, age10 := age / 10][, prolif_sd := as.numeric(scale(prolif))]
  if (lab == "GSE16011") {   # microarray: gene-level log2 matrix written by 08_build_gse16011.R
    e <- fread(file.path(src, "GSE16011", "gse16011_expression_symbols.tsv.gz")); setnames(e, 1, "gene")
    e <- e[gene %in% repair]; m <- as.matrix(e[, -1]); rownames(m) <- e$gene; m <- m[, colnames(m) %in% d$id, drop = FALSE]
    ex <- data.table(sample_key = colnames(m), t(m))
    d <- merge(d, ex, by.x = "id", by.y = "sample_key", suffixes = c("", ".rep"))
  } else if (lab == "TCGA") {
    ex <- rbindlist(lapply(c("gbm_tcga_pan_can_atlas_2018", "lgg_tcga_pan_can_atlas_2018"), function(s) {
      e <- fread(file.path(src, "cbioportal", s, "data_mrna_seq_v2_rsem.txt"))
      e <- e[Hugo_Symbol %in% repair][!duplicated(Hugo_Symbol)]
      m <- as.matrix(e[, -(1:2)]); rownames(m) <- e$Hugo_Symbol; m <- m[, colnames(m) %in% d$sample, drop = FALSE]
      data.table(sample_key = colnames(m), t(log2(pmax(m, 0) + 1))) }), fill = TRUE)
    d <- merge(d, ex, by.x = "sample", by.y = "sample_key", suffixes = c("", ".rep"))
  } else {
    ex <- rbindlist(lapply(c("693", "325"), function(tag) {
      f <- list.files(file.path(src, "cgga_unzipped"), pattern = paste0(tag, ".*RSEM-genes.*txt$"), full.names = TRUE)[1]
      e <- fread(f); setnames(e, 1, "gene"); e <- e[gene %in% repair][!duplicated(gene)]
      m <- as.matrix(e[, -1]); rownames(m) <- e$gene; m <- m[, colnames(m) %in% d$id, drop = FALSE]
      data.table(sample_key = colnames(m), t(log2(m + 1))) }), fill = TRUE)
    d <- merge(d, ex, by.x = "id", by.y = "sample_key", suffixes = c("", ".rep"))
  }
  d
}
cohort_labels <- c("TCGA", "CGGA", "GSE16011")
cohorts <- cohort_labels[file.exists(file.path(res, paste0(tolower(cohort_labels), "_analysis_table.tsv")))]
co <- setNames(lapply(cohorts, load_cohort), cohorts); nc <- length(cohorts)
## the per-gene columns brought in by the merge (TCGA/CGGA tables already hold BRCA1/BRCA2/RAD51 in upper case)
expressed <- function(d, g) { if (!g %in% names(d)) return(FALSE); v <- d[[g]]; !anyNA(v) && sd(v) > 0 && mean(v > 0) >= 0.7 }
genes <- repair[sapply(repair, function(g) all(sapply(co, expressed, g = g)))]
cat("Genes measured and expressed (non-zero in >=70% of tumours) in every cohort:", length(genes), "\n")

## ---- per-gene Cox models ----
fit_gene <- function(d, g, lab) {
  strat <- if (length(unique(d$cohort)) > 1) " + strata(cohort)" else ""
  d$x_sd <- as.numeric(scale(d[[g]]))
  fa <- coxph(as.formula(paste("Surv(os_months, os_event) ~ age10 + cns5 + x_sd", strat)), data = d)
  fb <- coxph(as.formula(paste("Surv(os_months, os_event) ~ age10 + cns5 + prolif_sd + x_sd", strat)), data = d)
  ca <- summary(fa)$coefficients["x_sd", ]; cb <- summary(fb)$coefficients["x_sd", ]
  data.table(cohort = lab, gene = g, rho_prolif = cor(d[[g]], d$prolif, method = "spearman"),
             hr_A = exp(ca["coef"]), lo_A = exp(ca["coef"] - 1.96 * ca["se(coef)"]), hi_A = exp(ca["coef"] + 1.96 * ca["se(coef)"]), p_A = ca["Pr(>|z|)"],
             hr_B = exp(cb["coef"]), lo_B = exp(cb["coef"] - 1.96 * cb["se(coef)"]), hi_B = exp(cb["coef"] + 1.96 * cb["se(coef)"]), p_B = cb["Pr(>|z|)"])
}
tab <- rbindlist(lapply(names(co), function(lab) rbindlist(lapply(genes, fit_gene, d = co[[lab]], lab = lab))))
tab[, `:=`(fdr_A = p.adjust(p_A, "BH"), fdr_B = p.adjust(p_B, "BH")), by = cohort]
for (s in names(sub_genes)) tab[, (paste0("in_", s)) := gene %in% sub_genes[[s]]]
w <- dcast(tab, gene ~ cohort, value.var = c("rho_prolif", "hr_A", "lo_A", "hi_A", "p_A", "fdr_A", "hr_B", "lo_B", "hi_B", "p_B", "fdr_B"))
## replication: FDR < 0.05 in every cohort with the same direction (strict), or FDR < 0.05 in at least one cohort
## and nominal p < 0.05 in all the others, same direction (lenient)
cols <- function(pre) paste0(pre, "_", cohorts)
same_dir <- function(x) apply(as.matrix(x), 1, function(v) length(unique(sign(log(v)))) == 1)
w[, rep_A := apply(as.matrix(.SD[, cols("fdr_A"), with = FALSE]) < 0.05, 1, all) & same_dir(.SD[, cols("hr_A"), with = FALSE])]
w[, rep_B := apply(as.matrix(.SD[, cols("fdr_B"), with = FALSE]) < 0.05, 1, all) & same_dir(.SD[, cols("hr_B"), with = FALSE])]
w[, rep_B_lenient := apply(as.matrix(.SD[, cols("fdr_B"), with = FALSE]) < 0.05, 1, any) &
                     apply(as.matrix(.SD[, cols("p_B"), with = FALSE]) < 0.05, 1, all) & same_dir(.SD[, cols("hr_B"), with = FALSE])]
## random-effects (DerSimonian-Laird) pooled HR per gene across cohorts
pool <- function(hr, lo, hi) {
  y <- log(hr); se <- (log(hi) - log(lo)) / (2 * 1.96); wt <- 1 / se^2; k <- length(y)
  fe <- sum(wt * y) / sum(wt); Q <- sum(wt * (y - fe)^2)
  tau2 <- if (k > 1) max(0, (Q - (k - 1)) / (sum(wt) - sum(wt^2) / sum(wt))) else 0
  ws <- 1 / (se^2 + tau2); m <- sum(ws * y) / sum(ws); sm <- sqrt(1 / sum(ws))
  list(hr = exp(m), lo = exp(m - 1.96 * sm), hi = exp(m + 1.96 * sm), p = 2 * pnorm(-abs(m / sm)), I2 = if (k > 1 && Q > 0) max(0, (Q - (k - 1)) / Q) else 0)
}
pl <- tab[, c(setNames(pool(hr_A, lo_A, hi_A), paste0(c("hr", "lo", "hi", "p", "I2"), "_A_pooled")),
              setNames(pool(hr_B, lo_B, hi_B), paste0(c("hr", "lo", "hi", "p", "I2"), "_B_pooled"))), by = gene]
pl[, `:=`(fdr_A_pooled = p.adjust(p_A_pooled, "BH"), fdr_B_pooled = p.adjust(p_B_pooled, "BH"))]
w <- merge(w, pl, by = "gene")
fwrite(tab, file.path(res, "table_dna_repair_genes_long.csv"))
fwrite(w, file.path(res, "table_dna_repair_genes_wide.csv"))

## ---- summary ----
sm <- tab[, .(genes = .N, sig_A = sum(fdr_A < 0.05), sig_A_adverse = sum(fdr_A < 0.05 & hr_A > 1), sig_B = sum(fdr_B < 0.05),
              median_rho = median(rho_prolif), rho_vs_logHR_A = cor(rho_prolif, log(hr_A), method = "spearman"),
              rho_vs_logHR_B = cor(rho_prolif, log(hr_B), method = "spearman")), by = cohort]
print(sm)
fwrite(sm, file.path(res, "table_dna_repair_summary.csv"))
cat("\nReplicated in every cohort (FDR < 0.05, same direction), age + CNS5 type:", sum(w$rep_A), "genes\n")
cat("Replicated after proliferation adjustment (FDR < 0.05 in every cohort):", sum(w$rep_B), "genes:", paste(w[rep_B == TRUE, gene], collapse = ", "), "\n")
cat("Lenient replication after proliferation (FDR < 0.05 in one, p < 0.05 in all others):", sum(w$rep_B_lenient), "genes:", paste(w[rep_B_lenient == TRUE, gene], collapse = ", "), "\n")
print(tab[gene %in% w[rep_B_lenient == TRUE, gene], .(gene, cohort, rho = round(rho_prolif, 2), HR_B = sprintf("%.2f (%.2f-%.2f)", hr_B, lo_B, hi_B), fdr_B = signif(fdr_B, 2))][order(gene, cohort)])
cat("\nPooled (random effects) FDR < 0.05, age + CNS5:", w[fdr_A_pooled < 0.05, .N], "genes (", w[fdr_A_pooled < 0.05 & hr_A_pooled > 1, .N], "adverse );",
    "after proliferation:", w[fdr_B_pooled < 0.05, .N], "genes (", w[fdr_B_pooled < 0.05 & hr_B_pooled > 1, .N], "adverse )\n")
print(w[fdr_B_pooled < 0.05, .(gene, HR_B_pooled = sprintf("%.2f (%.2f-%.2f)", hr_B_pooled, lo_B_pooled, hi_B_pooled), fdr = signif(fdr_B_pooled, 2), I2 = round(I2_B_pooled, 2))][order(-abs(log(as.numeric(substr(HR_B_pooled, 1, 4)))))])
cat("\nBRCA2 rank among repair genes by age+CNS5 HR:", paste(sapply(cohorts, function(l) paste0(l, " ", tab[cohort == l][order(-hr_A), which(gene == "BRCA2")])), collapse = ", "), "of", length(genes), "\n")

## ---- DNA-repair scores ----
score_models <- function(d, gs, lab) {
  gs <- intersect(gs, genes); z <- scale(as.matrix(d[, ..gs])); d$score <- rowMeans(z)
  strat <- if (length(unique(d$cohort)) > 1) " + strata(cohort)" else ""; d$s_sd <- as.numeric(scale(d$score))
  f <- function(rhs) { s <- summary(coxph(as.formula(paste("Surv(os_months, os_event) ~", rhs, strat)), data = d))
    sprintf("%.2f (%.2f-%.2f), p = %s", s$conf.int["s_sd", 1], s$conf.int["s_sd", 3], s$conf.int["s_sd", 4], format.pval(s$coefficients["s_sd", 5], digits = 2, eps = 1e-3)) }
  data.table(cohort = lab, n_genes = length(gs), rho_prolif = round(cor(d$score, d$prolif, method = "spearman"), 2),
             unadjusted = f("s_sd"), age_cns5 = f("age10 + cns5 + s_sd"), age_cns5_prolif = f("age10 + cns5 + prolif_sd + s_sd"))
}
sc <- rbindlist(lapply(names(co), function(lab) rbind(cbind(score = "All DNA repair", score_models(co[[lab]], genes, lab)),
                                                      cbind(score = "Homologous recombination", score_models(co[[lab]], sub_genes$HR, lab)))))
print(sc); fwrite(sc, file.path(res, "table_dna_repair_scores.csv"))

## ---- figure 6: HR vs correlation with proliferation ----
pd <- melt(tab[, .(cohort, gene, rho_prolif, `Adjusted for age and CNS5 type` = hr_A, `Also adjusted for proliferation` = hr_B,
                   sigA = fdr_A < 0.05, sigB = fdr_B < 0.05)], id.vars = c("cohort", "gene", "rho_prolif", "sigA", "sigB"), variable.name = "model", value.name = "hr")
pd[, sig := ifelse(model == "Adjusted for age and CNS5 type", sigA, sigB)]
pd[, cohort := factor(cohort, levels = cohorts)]
lab_genes <- unique(c("BRCA2", "BRCA1", "RAD51", w[rep_B == TRUE, gene]))
pd[, lab := ifelse(gene %in% lab_genes, gene, NA_character_)]
ink <- "#191919"; ink2 <- "#666666"
f6 <- ggplot(pd, aes(rho_prolif, hr)) + geom_hline(yintercept = 1, colour = ink2, linewidth = 0.4) +
  geom_point(aes(colour = sig), size = 1.3, alpha = 0.75) +
  geom_text_repel(aes(label = lab), size = 2.8, colour = ink, min.segment.length = 0, max.overlaps = Inf, na.rm = TRUE, seed = 1, box.padding = 0.4) +
  facet_grid(model ~ cohort) + scale_y_log10(breaks = c(0.6, 0.7, 0.8, 1, 1.25, 1.5, 2)) +
  scale_colour_manual(values = c(`FALSE` = "#bdbdbd", `TRUE` = "#257de0"), labels = c("Not significant (FDR 0.05 or above)", "FDR below 0.05"), name = NULL) +
  labs(x = "Spearman correlation with the proliferation score", y = "Hazard ratio per 1 SD higher expression (log scale)") +
  theme_minimal(base_size = 10) + theme(panel.grid.minor = element_blank(), legend.position = "top",
    strip.text = element_text(face = "bold", colour = ink), axis.title = element_text(colour = ink))
ggsave(file.path(res, "fig6_dna_repair_screen.png"), f6, width = 1.5 + 3.3 * nc, height = 6.5, dpi = 300, bg = "white")
cat("DNA-repair screen written to", res, "\n")
