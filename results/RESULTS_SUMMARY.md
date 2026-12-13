# BRCA2 expression and survival in adult diffuse glioma: re-analysis results

Generated 13 Dec 2026. Everything here is reproduced by `scripts/run_all.R` from the unmodified files in `source_data/`.

## Bottom line

1. In both cohorts, higher BRCA2 expression is linked to shorter overall survival, and the link survives adjustment for age and WHO CNS5 tumour type: HR 1.31 per SD in TCGA and 1.27 per SD in CGGA.
2. Adding a tumour proliferation score removes the link completely in both cohorts: HR 1.11 (p = 0.34) in TCGA and 1.00 (p = 0.96) in CGGA. BRCA2 adds no prognostic discrimination beyond proliferation.
3. In IDH-wildtype glioblastoma, BRCA2 is not prognostic in either cohort.
4. In IDH-mutant astrocytoma, TCGA showed an independent effect even after adjustment for grade and proliferation (HR 2.65). This did **not** replicate in CGGA (HR 1.03), so treat it as hypothesis-generating only.

**Defensible headline:** BRCA2 expression is a marker of tumour proliferation rather than an independent prognostic factor in adult diffuse glioma. This finding is consistent across two independent cohorts.

## Cohorts

| | TCGA (discovery) | CGGA (validation) |
|---|---|---|
| Source | cBioPortal PanCanAtlas GBM + LGG (expression, outcomes, copy number); Ceccarelli 2016 merged cohort (IDH, 1p/19q, grade, TERT, MGMT, +7/−10) | CGGA mRNAseq_693 + mRNAseq_325 releases (Zhao 2021) |
| Expression | RSEM (PanCanAtlas batch-corrected), log2(x+1) | RSEM FPKM, log2(x+1) |
| Inclusion | primary tumour, age ≥ 18, CNS5 type assignable, OS > 0 | primary tumour, age ≥ 18, CNS5 type assignable, OS > 0 |
| Patients / deaths | 652 / 241 | 552 / 327 |
| Oligodendroglioma, IDH-mut 1p/19q-codel | 164 | 115 |
| Astrocytoma, IDH-mut | 255 | 166 |
| Glioblastoma, IDH-wt | 208 | 177 |
| IDH-wt diffuse glioma, NEC | 25 | 94 |

TCGA flow: 667 patients with primary-tumour RNA-seq. Exclusions were 2 with missing age, 2 under 18, 8 with unknown IDH/1p19q status, and 3 with missing or zero follow-up, leaving 652. Of these, 69 TCGA "LGG" IDH-wildtype tumours were reclassified as glioblastoma, IDH-wt, because they had TERT promoter mutation, EGFR amplification or +7/−10 (WHO CNS5 2021). IDH-mutant astrocytomas with CDKN2A/B homozygous deletion were graded as 4. CGGA has no TERT, EGFR or CDKN2A data, so IDH-wt grade 2–3 tumours stay as "NEC" there.

## Main results (HR for death per 1 SD higher BRCA2)

| Model | TCGA | CGGA |
|---|---|---|
| Unadjusted | 2.01 (1.77–2.29), p < 0.001 | 1.47 (1.33–1.62), p < 0.001 |
| + age, CNS5 type | **1.31 (1.12–1.53), p < 0.001** | **1.27 (1.13–1.43), p < 0.001** |
| + age, CNS5 type, proliferation | **1.11 (0.90–1.37), p = 0.34** | **1.00 (0.86–1.17), p = 0.96** |
| Stratified by type + age | 1.32 (1.13–1.55) | 1.25 (1.11–1.41) |
| Stratified by type + age + proliferation | 1.08 (0.88–1.34) | 1.01 (0.86–1.17) |
| + age, type, grade | 1.22 (1.04–1.44) | 1.20 (1.07–1.34) |
| + age, type, MGMT | 1.31 (1.11–1.54) | 1.21 (1.07–1.37) |
| MKI67 alone instead of proliferation score | 1.14 (0.87–1.48) | 1.03 (0.87–1.21) |

Discrimination (Harrell C):
- TCGA: age + type gives 0.846, adding BRCA2 gives 0.850, adding proliferation gives 0.852, and adding proliferation + BRCA2 gives 0.852. The bootstrap optimism-corrected gain from BRCA2 is +0.005.
- CGGA: the same four models give 0.776, 0.784, 0.790 and 0.790.

BRCA2 correlates with the proliferation score at Spearman rho 0.82 in TCGA and 0.59 in CGGA, and with MKI67 at 0.84 and 0.71.

### Within tumour type (age-adjusted; then + proliferation)

| Type | TCGA | CGGA |
|---|---|---|
| Glioblastoma, IDH-wt | 0.99 (0.81–1.21); 0.84 (0.66–1.07) | 1.14 (0.95–1.36); 1.08 (0.86–1.35) |
| Astrocytoma, IDH-mut | 1.95 (1.46–2.60); 2.22 (1.33–3.71) | 1.33 (1.07–1.66); 0.94 (0.70–1.25) |
| Astrocytoma, IDH-mut + grade + proliferation | 2.65 (1.55–4.53), 49 deaths | 1.03 (0.76–1.39), 89 deaths |
| Oligodendroglioma (21 and 19 deaths, underpowered) | 1.80 (1.04–3.13); 2.24 (0.67–7.44) | 0.89 (0.38–2.12); 0.57 (0.22–1.44) |
| BRCA2 × type interaction | p < 0.001 | p = 0.73 |

## Comparator genes: BRCA1 and RAD51 (added 13 Dec 2026)

Same models as BRCA2, all patients (HR per SD; CGGA stratified by dataset). Full table: `table_comparator_genes.csv`, figure: `fig5_comparator_genes.png`.

| Gene | Cohort | rho with proliferation | Age + CNS5 type | + proliferation |
|---|---|---|---|---|
| BRCA2 | TCGA | 0.82 | 1.31 (1.12–1.53) | 1.11 (0.90–1.37), p = 0.34 |
| BRCA2 | CGGA | 0.59 | 1.27 (1.13–1.43) | 1.00 (0.86–1.17), p = 0.96 |
| BRCA1 | TCGA | 0.70 | 1.24 (1.07–1.44) | 1.10 (0.93–1.31), p = 0.26 |
| BRCA1 | CGGA | 0.76 | 1.54 (1.36–1.74) | 1.35 (1.13–1.62), p < 0.001 |
| RAD51 | TCGA | 0.96 | 1.33 (1.13–1.56) | 0.89 (0.57–1.38), p = 0.60 |
| RAD51 | CGGA | 0.91 | 1.44 (1.28–1.62) | 1.13 (0.87–1.47), p = 0.37 |

RAD51 behaves like BRCA2 (and is almost collinear with proliferation). BRCA1 keeps an association after proliferation adjustment in CGGA only, so it is reported as unreplicated. None of the three genes is associated with survival within IDH-wt glioblastoma after proliferation adjustment.

Also added: `table1_cohort_characteristics.csv` (Table 1, from `scripts/06_table1.R`). Figures no longer carry in-image titles (journal style: titles go in the legends).

## Checks and caveats

- Proportional hazards: in the pooled model, tumour type and age violate it, but BRCA2 does not. Models stratified by type give the same answer.
- Linearity: there is some non-linearity in TCGA (spline p = 0.01) but none in CGGA (p = 0.28). The report uses a linear term; adding a spline sensitivity figure is worth considering.
- Proliferation score: the mean z-score of the 11-gene PAM50 proliferation cluster (BIRC5, CCNB1, CDC20, NUF2, CEP55, NDC80, MKI67, PTTG1, RRM2, TYMS, UBE2C; Nielsen et al. 2010). MKI67 alone gives the same conclusion.
- CGGA BRCA2 levels are low (FPKM mostly below 2), so the measurement there is noisier.
- KPS is missing for about half of TCGA patients and extent of resection is not available, so neither is in the models. Treatment varies across both cohorts.
- The subgroup analyses are exploratory and multiple, so the TCGA astrocytoma signal needs independent confirmation.

## Files

- `scripts/01_build_tcga.R`, `02_build_cgga.R`: build the analysis tables and assign WHO CNS5 types.
- `scripts/03_models.R`: Cox models, proportional-hazards and linearity checks, subgroup models, C-index and bootstrap validation.
- `scripts/04_figures_tables.R`: figures and `table_brca2_hazard_ratios.csv`.
- `scripts/05_comparator_genes.R`: BRCA1/RAD51 comparator models and Fig. 5.
- `scripts/06_table1.R`: cohort characteristics (Table 1).
- `manuscript/build_manuscript.js`: builds the manuscript draft .docx from the results folder.
- `results/*_models.txt`: the full model output for each cohort.
- `results/fig1–fig5*.png`: BRCA2 by tumour type, BRCA2 vs proliferation, the forest plot, and KM curves by tumour type.
