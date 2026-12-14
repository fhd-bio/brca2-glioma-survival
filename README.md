# BRCA2 expression and survival in adult diffuse glioma

Analysis code for the manuscript *"BRCA2 expression in adult diffuse glioma reflects proliferation rather than independent prognosis: a three-cohort study using the 2021 WHO classification"* (in preparation).

The study asks whether BRCA2 mRNA expression predicts overall survival in adult diffuse glioma once age, WHO CNS5 tumour type and tumour proliferation are taken into account. TCGA (652 patients) is the discovery cohort; CGGA (552 patients) and GSE16011 (203 patients) are validation cohorts. BRCA1 and RAD51 are analysed as comparators, and 407 DNA-repair genes are screened with the same models.

**Main result:** after adjustment for age and CNS5 type, BRCA2 is associated with shorter survival (pooled HR per SD 1.23, 95% CI 1.11–1.36), but not after further adjustment for an 11-gene proliferation score (pooled HR 1.02, 0.91–1.14; I² 0%). No DNA-repair gene is consistently adverse once proliferation is accounted for. See `results/RESULTS_SUMMARY.md`.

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
| `scripts/07_dna_repair_screen.R` | DNA-repair gene screen (GO:0006281) across all cohorts and Figure 6 |
| `scripts/08_build_gse16011.R` | Builds the GSE16011 analysis table and gene-symbol expression matrix, and assigns WHO CNS5 types (IDH1, 1p/19q) |
| `scripts/09_manuscript_tables.R` | Manuscript tables, the two-panel manuscript Figure 1 and Supplementary Table S5 |
| `scripts/run_all.R` | Runs every step in order |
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
  GSE16011/                       GSE16011_series_matrix.txt.gz, GlioVis_Gravendeel_pheno_<date>.txt
```

- **TCGA** (cBioPortal datahub): run `Rscript scripts/00_get_tcga_data.R`. Files come from `https://media.githubusercontent.com/media/cBioPortal/datahub/master/public/<study>/<file>`. The GBM PanCanAtlas patient clinical file was missing from the datahub repository in December 2026, so the script rebuilds it from the cBioPortal web API (`/api/studies/gbm_tcga_pan_can_atlas_2018/clinical-data`).
- **CGGA**: download the four zip files above from http://www.cgga.org.cn (mRNAseq_693 and mRNAseq_325, expression and clinical data) and put them in `source_data/`.
- **GSE16011** (Gravendeel et al. 2009): download `GSE16011_series_matrix.txt.gz` from GEO (https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE16011) and the Gravendeel clinical/molecular table (survival, IDH1, 1p and 19q LOH) from the GlioVis portal (http://gliovis.bioinfo.cnio.es), saved as `GlioVis_Gravendeel_pheno_<date>.txt`.

The analysis in the manuscript used files downloaded in December 2026.

## Running

Requires R ≥ 4.1 (the manuscript used R 4.3.3) with `data.table`, `survival`, `rms`, `ggplot2`, `scales`, `ggrepel`, `patchwork`, the Bioconductor package `org.Hs.eg.db` (scripts 07 and 08) and, for the download script, `jsonlite`:

```r
install.packages(c("data.table", "survival", "rms", "ggplot2", "scales", "ggrepel", "patchwork", "jsonlite"))
BiocManager::install("org.Hs.eg.db")
```

From the repository root:

```sh
Rscript scripts/00_get_tcga_data.R   # TCGA downloads (CGGA and GSE16011 by hand, see above)
Rscript scripts/run_all.R            # rebuilds every file in results/
```

The bootstrap step in `03_models.R` takes a few minutes.

## Methods in brief

- Expression is log2(x + 1) and standardised within cohort; hazard ratios are per 1 SD.
- Proliferation score: mean z-score of the 11-gene PAM50 proliferation cluster (BIRC5, CCNB1, CDC20, CEP55, MKI67, NDC80, NUF2, PTTG1, RRM2, TYMS, UBE2C).
- Outcome: overall survival in months. CGGA models are stratified by dataset (693 vs 325).
- Cohort estimates are pooled with DerSimonian–Laird random effects.
- DNA-repair genes: GO:0006281 with non-IEA evidence (org.Hs.eg.db), excluding the proliferation genes and genes expressed in fewer than 70% of samples in any cohort (407 genes); Benjamini–Hochberg FDR within each cohort.
- Adults (≥18 years), primary tumours, assignable CNS5 type and follow-up > 0.

## Data sources to cite

TCGA PanCanAtlas via cBioPortal (Cerami et al. 2012; Gao et al. 2013), TCGA Pan-Cancer Clinical Data Resource (Liu et al. 2018), Ceccarelli et al. 2016, CGGA (Zhao et al. 2021), GSE16011 (Gravendeel et al. 2009) and GlioVis (Bowman et al. 2017).
