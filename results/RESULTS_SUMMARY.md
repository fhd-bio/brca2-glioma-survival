# BRCA2 expression and survival in adult diffuse glioma: re-analysis results

Updated 14 Dec 2026 (three cohorts and DNA-repair gene screen). Everything here is reproduced by `scripts/run_all.R` from the unmodified files in `source_data/`.

## Bottom line

1. Across three cohorts (1,407 patients, 750 deaths), higher BRCA2 expression is linked to shorter overall survival after adjustment for age and WHO CNS5 tumour type: pooled HR 1.23 (1.11–1.36) per SD, I² 35%.
2. Adding a tumour proliferation score removes the link: pooled HR 1.02 (0.91–1.14), p = 0.71, I² 0%. The proliferation score itself stays prognostic (pooled HR 1.34). BRCA2 adds almost nothing to discrimination.
3. In IDH-wildtype glioblastoma, BRCA2 is not prognostic in any cohort (pooled age-adjusted HR 1.05, 0.93–1.19).
4. The TCGA-only signal in IDH-mutant astrocytoma (HR 2.65 after grade and proliferation) did **not** replicate in CGGA (1.03) or GSE16011 (1.10). Treat it as hypothesis-generating only.
5. The same pattern holds across 407 DNA-repair genes: before proliferation adjustment many look adverse, and these are the genes most correlated with proliferation. After adjustment, no gene is consistently adverse in all three cohorts.

**Headline:** BRCA2 expression is a marker of tumour proliferation rather than an independent prognostic factor in adult diffuse glioma, and this is true of DNA-repair genes generally.

## Cohorts

| | TCGA (discovery) | CGGA (validation 1) | GSE16011 (validation 2) |
|---|---|---|---|
| Source | cBioPortal PanCanAtlas GBM + LGG; Ceccarelli 2016 molecular annotation | CGGA mRNAseq_693 + mRNAseq_325 (Zhao 2021) | GEO GSE16011 (Gravendeel 2009), clinical and IDH/1p19q from GlioVis |
| Platform | RNA-seq, RSEM, log2(x+1) | RNA-seq, FPKM, log2(x+1) | Affymetrix U133 Plus 2.0, Entrez custom CDF (GPL8542), log2 |
| Patients / deaths | 652 / 241 | 552 / 327 | 203 / 182 |
| Median age | 46 | 44 | 51 |
| Oligodendroglioma, IDH-mut 1p/19q-codel | 164 | 115 | 25 |
| Astrocytoma, IDH-mut | 255 | 166 | 49 |
| Glioblastoma, IDH-wt | 208 | 177 | 89 |
| IDH-wt diffuse glioma, NEC | 25 | 94 | 40 |
| Median follow-up (months) | 28.9 | 89.4 | 150.7 |

TCGA flow: 667 patients with primary-tumour RNA-seq, minus 2 with missing age, 2 under 18, 8 with unknown IDH/1p19q and 3 with missing or zero follow-up, leaving 652. 69 TCGA "LGG" IDH-wildtype tumours were reclassified as glioblastoma, IDH-wt (TERT promoter mutation, EGFR amplification or +7/−10). IDH-mutant astrocytomas with CDKN2A/B homozygous deletion were graded as 4. CGGA and GSE16011 have no TERT, EGFR or CDKN2A data, so IDH-wt grade 2–3 tumours stay as "NEC" there.

GSE16011 flow (`gse16011_analysis_table_flow.csv`): 284 samples, minus 8 non-tumour and 8 pilocytic (268 diffuse gliomas), 2 under 18 or no age (266), 52 without IDH status, 6 IDH-mutant oligodendroglial or mixed tumours without 1p/19q status, and 5 without survival, leaving 203. Codeletion = LOH of both 1p and 19q (partial LOH counted as non-codeleted). IDH-mutant astrocytic or GBM histology with unknown 1p/19q was assigned to astrocytoma. Codeleted grade 4 tumours were set to grade 3.

## Main results (HR for death per 1 SD higher BRCA2)

| Model | TCGA | CGGA | GSE16011 | Pooled (random effects) |
|---|---|---|---|---|
| Unadjusted | 2.01 (1.77–2.29) | 1.47 (1.33–1.62) | 1.11 (0.97–1.27) | 1.49 (1.09–2.02), I² 95% |
| + age, CNS5 type | **1.31 (1.12–1.53)** | **1.27 (1.13–1.43)** | 1.10 (0.95–1.28) | **1.23 (1.11–1.36), I² 35%** |
| + age, CNS5 type, proliferation | **1.11 (0.90–1.37), p = 0.34** | **1.00 (0.86–1.17), p = 0.96** | **0.95 (0.74–1.22), p = 0.69** | **1.02 (0.91–1.14), p = 0.71, I² 0%** |
| Stratified by type + age + proliferation | 1.08 | 1.01 | 0.99 | 1.02 (0.92–1.14) |
| + age, type, grade | 1.22 | 1.20 | 1.07 | 1.17 (1.08–1.27) |
| MKI67 instead of proliferation score | 1.14 | 1.03 | 1.11 | 1.07 (0.95–1.21) |
| Proliferation score (reference) | 1.44 | 1.47 | 1.15 | 1.34 (1.14–1.58) |

Discrimination (Harrell C), age + type → + BRCA2 → + proliferation → + both: TCGA 0.846, 0.850, 0.852, 0.852; CGGA 0.776, 0.784, 0.790, 0.790; GSE16011 0.729, 0.733, 0.737, 0.738.

BRCA2 correlates with the proliferation score at Spearman rho 0.82 (TCGA), 0.59 (CGGA) and 0.78 (GSE16011). The BRCA2 microarray signal in GSE16011 is low (mean log2 about 4.5), so the unadjusted effect is weaker there.

### Within tumour type

| Type | TCGA | CGGA | GSE16011 | Pooled |
|---|---|---|---|---|
| Glioblastoma, IDH-wt: age | 0.99 | 1.14 | 0.97 | 1.05 (0.93–1.19) |
| Glioblastoma, IDH-wt: age + proliferation | 0.84 | 1.08 | 1.15 | 0.98 (0.82–1.19) |
| Astrocytoma, IDH-mut: age + grade + proliferation | 2.65 (1.55–4.53) | 1.03 (0.76–1.39) | 1.10 (0.77–1.59) | 1.38 (0.84–2.25), I² 79% |
| BRCA2 × type interaction | p < 0.001 | p = 0.73 | p = 0.20 | |

Oligodendroglioma subgroups are underpowered (21, 19 and 21 deaths).

## Comparator genes (age + CNS5 type → + proliferation)

| Gene | TCGA | CGGA | GSE16011 | Pooled after proliferation |
|---|---|---|---|---|
| BRCA2 | 1.31 → 1.11 | 1.27 → 1.00 | 1.10 → 0.95 | 1.02 (0.91–1.14) |
| BRCA1 | 1.24 → 1.10 | 1.54 → 1.35 | 1.03 → 0.85 | 1.09 (0.85–1.40), I² 79% |
| RAD51 | 1.33 → 0.89 | 1.44 → 1.13 | 0.98 → 0.68 | 0.88 (0.62–1.23), I² 73% |

BRCA1 keeps an effect after proliferation adjustment in CGGA only, so it is unreplicated. RAD51 is almost collinear with proliferation (rho 0.96, 0.91, 0.79), so its adjusted estimates are unstable (the GSE16011 0.68 is a collinearity artefact).

## DNA-repair gene screen (`scripts/07_dna_repair_screen.R`, Fig. 6, Table S5)

- Gene set: GO:0006281 (DNA repair), non-IEA annotations from org.Hs.eg.db, minus the 11 proliferation genes, expressed in ≥70% of samples in every cohort: 407 genes.
- Model A (age + CNS5 type), FDR < 0.05: 28 genes in TCGA (24 adverse), 178 in CGGA (171 adverse), 47 in GSE16011 (11 adverse). Pooled: 47 significant, 45 adverse. The genes with larger hazard ratios are the ones most correlated with proliferation (Spearman rho between the gene's correlation with proliferation and its log HR: 0.60, 0.75, 0.54).
- BRCA2 ranks 29 of 407 in pooled model A.
- Model B (+ proliferation): no gene is significant with the same direction in all three cohorts (strict replication: 0). Lenient replication (FDR < 0.05 in one cohort, p < 0.05 in the others) gives 6 genes, all protective: FEN1, NSMCE4A, PARP2, RFC4, VPS72, WDR33. Pooled model B: 56 genes at FDR < 0.05, 53 protective; the 3 adverse (PARP9, TTF2, EYA3) do not reach p < 0.05 in all three cohorts.
- Scores: an all-repair score and a homologous-recombination score are adverse or null before proliferation adjustment and null or protective after it (`table_dna_repair_scores.csv`).

## Checks and caveats

- Proportional hazards: tumour type and age violate it in the pooled model, but BRCA2 does not; models stratified by type give the same answer.
- Linearity: some non-linearity in TCGA (spline p = 0.01), none in CGGA (p = 0.28).
- Proliferation score: mean z-score of the 11-gene PAM50 proliferation cluster (BIRC5, CCNB1, CDC20, NUF2, CEP55, NDC80, MKI67, PTTG1, RRM2, TYMS, UBE2C; Nielsen et al. 2010). MKI67 alone gives the same conclusion.
- Pooling: DerSimonian–Laird random effects across cohort-level estimates.
- KPS and extent of resection are not available consistently, and treatment varies across cohorts. GSE16011 has no MGMT data.
- Subgroup analyses are exploratory.

## Files

- `scripts/01_build_tcga.R`, `02_build_cgga.R`, `08_build_gse16011.R`: build the analysis tables and assign WHO CNS5 types.
- `scripts/03_models.R`: Cox models, checks, subgroups, C-index and bootstrap validation (run once per cohort).
- `scripts/04_figures_tables.R`: Figs 1–4, `table_brca2_hazard_ratios.csv` and the pooled table.
- `scripts/05_comparator_genes.R`: BRCA1/RAD51 comparators and Fig. 5.
- `scripts/06_table1.R`: Table 1.
- `scripts/07_dna_repair_screen.R`: DNA-repair gene screen and Fig. 6.
- `scripts/09_manuscript_tables.R`: manuscript tables, manuscript Fig. 1 and Supplementary Table S5.
- `manuscript/build_manuscript_noa.js`: builds the Neuro-Oncology Advances manuscript and supplementary .docx files from this folder.
