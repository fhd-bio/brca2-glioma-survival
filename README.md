# BRCA2 expression and survival in adult diffuse glioma

Analysis code for the manuscript *"BRCA2 expression in adult diffuse glioma reflects tumour proliferation rather than independent prognosis: a two-cohort analysis using the 2021 WHO classification"* (in preparation).

The study asks whether BRCA2 mRNA expression predicts overall survival in adult diffuse glioma once age, WHO CNS5 tumour type and tumour proliferation are taken into account. TCGA (652 patients) is the discovery cohort and CGGA (552 patients) the validation cohort. BRCA1 and RAD51 are analysed as comparators.

**Main result:** BRCA2 is associated with shorter survival before adjustment (HR per SD 2.01 in TCGA, 1.47 in CGGA) and after adjustment for age and CNS5 type (1.31 and 1.27), but not after adjustment for an 11-gene proliferation score (1.11, p = 0.34; 1.00, p = 0.96). See `results/RESULTS_SUMMARY.md`.

## What is in this repository

| Path | Contents |
|---|---|
| `scripts/00_get_tcga_data.R` | Downloads the TCGA files from the cBioPortal datahub and rebuilds the GBM patient clinical table from the cBioPortal API |
| `scripts/01_build_tcga.R` | Builds the TCGA analysis table and assigns WHO CNS5 types (IDH, 1p/19q, CDKN2A/B, TERT, EGFR, +7/−10) |
| `scripts/02_build_cgga.R` | Builds the CGGA analysis table (mRNAseq_693 + mRNAseq_325, primary tumours) |
| `scripts/03_models.R` | Cox models, likelihood-ratio tests, C-index and bootstrap validation, proportional-hazards and linearity checks, subgroup and sensitivity models |
| `scripts/04_figures_tables.R` | Figures 1–4 and the BRCA2 hazard-ratio table |
| `scripts/05_comparator_genes.R` | BRCA1 and RAD51 comparator models and Figure 5 |
| `scripts/06_table1.R` | Cohort characteristics (Table 1) |
| `scripts/run_all.R` | Runs steps 01–06 in order |
| `results/` | Aggregate outputs: model reports, summary tables (CSV) and figures (PNG, 300 dpi) |

Raw data and patient-level tables are not included. They are public but must be downloaded from the original resources (below), and `run_all.R` regenerates everything else.

## Data

Place the files in this layout:

```
source_data/
  cbioportal/
    gbm_tcga_pan_can_atlas_2018/   data_clinical_patient_from_api.tsv, data_clinical_sample.txt, data_cna.txt, data_mrna_seq_v2_rsem.txt
    lgg_tcga_pan_can_atlas_2018/   data_clinical_patient.txt, data_clinical_sample.txt, data_cna.txt, data_mrna_seq_v2_rsem.txt
    lgggbm_tcga_pub/               data_clinical_patient.txt, data_clinical_sample.txt
  CGGA.mRNAseq_693.RSEM-genes.20200506.txt.zip
  CGGA.mRNAseq_693_clinical.20200506.txt.zip
  CGGA.mRNAseq_325.RSEM-genes.20200506.txt.zip
  CGGA.mRNAseq_325_clinical.20200506.txt.zip
```

- **TCGA** (cBioPortal datahub): run `Rscript scripts/00_get_tcga_data.R`. Files come from `https://media.githubusercontent.com/media/cBioPortal/datahub/master/public/<study>/<file>`. The GBM PanCanAtlas patient clinical file was missing from the datahub repository in December 2026, so the script rebuilds it from the cBioPortal web API (`/api/studies/gbm_tcga_pan_can_atlas_2018/clinical-data`).
- **CGGA**: download the four zip files above from http://www.cgga.org.cn (mRNAseq_693 and mRNAseq_325, expression and clinical data) and put them in `source_data/`.

The analysis in the manuscript used files downloaded in December 2026.

## Running

Requires R ≥ 4.1 (the manuscript used R 4.3.3) with `data.table`, `survival`, `rms`, `ggplot2`, `scales` and, for the download script, `jsonlite`:

```r
install.packages(c("data.table", "survival", "rms", "ggplot2", "scales", "jsonlite"))
```

From the repository root:

```sh
Rscript scripts/00_get_tcga_data.R   # TCGA downloads (CGGA by hand, see above)
Rscript scripts/run_all.R            # rebuilds every file in results/
```

The bootstrap step in `03_models.R` takes a few minutes.

## Methods in brief

- Expression is log2(x + 1) and standardised within cohort; hazard ratios are per 1 SD.
- Proliferation score: mean z-score of the 11-gene PAM50 proliferation cluster (BIRC5, CCNB1, CDC20, CEP55, MKI67, NDC80, NUF2, PTTG1, RRM2, TYMS, UBE2C).
- Outcome: overall survival in months. CGGA models are stratified by dataset (693 vs 325).
- Adults (≥18 years), primary tumours, assignable CNS5 type and follow-up > 0.

## Data sources to cite

TCGA PanCanAtlas via cBioPortal (Cerami et al. 2012; Gao et al. 2013), TCGA Pan-Cancer Clinical Data Resource (Liu et al. 2018), Ceccarelli et al. 2016, and CGGA (Zhao et al. 2021).
