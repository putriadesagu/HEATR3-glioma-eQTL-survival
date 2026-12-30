# HEATR3-glioma-eQTL-survival

R code for the study:

> **Expression of the germline glioma risk gene HEATR3 tracks molecular class and explains its apparent prognostic value in diffuse glioma.**
> Saputri A, Dwianingsih EK. *[Journal, year, DOI — to be added after publication]*

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24468649.svg)](https://doi.org/10.5281/zenodo.25795065)

Zenodo archive: https://doi.org/10.5281/zenodo.25795065

Repository: https://github.com/putriadesagu/HEATR3-glioma-eQTL-survival

---

## What this repository does

The analysis links three layers of public data:

1. **Germline risk** — genome-wide significant glioma associations from the NHGRI-EBI GWAS Catalog (keyword "glioblastoma"), mapped to candidate genes.
2. **Germline regulation in normal brain** — cis-eQTL evidence for those genes in GTEx v8 brain cortex. Six genes with eQTL support were carried forward: *HEATR3*, *LMF1*, *EGFR*, *RTEL1*, *SLC16A8* and *MIR4300HG*.
3. **Tumor expression and survival** — TCGA grade 2–3 and grade 4 glioma (UCSC Xena, GDC) and the Chinese Glioma Genome Atlas (CGGA-693).

The TCGA histological grade 2–3 cohort was reclassified according to the 2021 WHO classification of CNS tumors (CNS5) using IDH, 1p/19q codeletion, *TERT* promoter status, chromosome +7/−10, *EGFR* amplification and homozygous *CDKN2A/B* deletion. Survival analyses were then repeated within CNS5 molecular groups, in TCGA grade 4 glioma and in IDH-mutant tumors from CGGA-693.

### Main findings

- The top brain-cortex eQTLs of *HEATR3* tag the 16q12.1 glioblastoma risk variant rs10852606 (r² = 0.99).
- *HEATR3* expression tracks molecular glioma type in TCGA and CGGA: highest in glioblastoma, IDH-wildtype, lowest in oligodendroglioma; it also correlates with a proliferation score.
- Under histological labels *HEATR3* appeared prognostic (HR per SD 1.28, 95% CI 1.06–1.55), but 91 of 512 "grade 2–3" tumors met CNS5 grade 4 criteria.
- Within CNS5 grade 2–3 glioma, *HEATR3* was not prognostic in TCGA, CGGA or the pooled analysis (HR 0.99, 95% CI 0.83–1.19), nor in grade 4 glioma, and it added no information beyond proliferation.

---

## Scripts

Scripts are numbered in the order they should be run. Set `BASE` at the top of each script to your local data folder.

### Gene nomination, eQTL screen and histological-grade analyses (01–06)

*[Keep the existing descriptions of scripts 01–06 here.]* These scripts query the GWAS Catalog, screen GTEx brain-cortex cis-eQTLs, prepare the TCGA and CGGA data, and run the original survival analyses by histological grade (Cox models, Kaplan–Meier curves, proliferation adjustment, GSEA). Their outputs are used as inputs by scripts 07–11.

### Reanalysis under CNS5 (07–11)

| Script | Purpose | Main outputs (folder) |
|---|---|---|
| `07_grade4_IDH_sensitivity.R` | Adds IDH status (TCGA pan-glioma table via TCGAbiolinks) to TCGA grade 4 glioma and refits the *HEATR3* Cox model with IDH as covariate, as strata and in IDH-wildtype tumors | `SUMMARY_grade4_IDH.txt`, `Grade4_HEATR3_IDH_sensitivity.csv` (`results_final`) |
| `08_grade4_IDH_FigS3_TableS3.R` | Forest plot and Word table of the grade 4 IDH sensitivity analysis | Figure and Word table (`results_final`) |
| `09_CNS5_reclassification_HEATR3.R` | First CNS5 reclassification of TCGA grade 2–3 (IDH, 1p/19q, *TERT* promoter, +7/−10, *EGFR*) and *HEATR3* models in CNS5 subsets | `SUMMARY_CNS5.txt` (`results_final`) |
| `10_CNS5_full_reanalysis.R` | Full reanalysis: CNS5 groups including *CDKN2A/B*; six genes in CNS5 grade 2–3 vs grade 4 with gene × cohort interaction; *HEATR3* models, subgroups and time-varying HR; CGGA IDH-mutant replication and fixed-effect pooling; Kaplan–Meier curves; proliferation adjustment and C-index; genome-wide ranking; tumors reclassified to grade 4 | `SUMMARY_CNS5_full.txt`, tables T0–T5 and TS, Figures 4–6 and S3 (`results_cns5`) |
| `11_HEATR3_by_molecular_class_CGGA.R` | *HEATR3* expression by molecular type in TCGA and in all CGGA-693 primary gliomas (grades 2–4); pairwise tests, grade and proliferation correlations; two-panel figure | `SUMMARY_HEATR3_by_class.txt`, `T6_*.csv`, Figure 3 (`results_cns5`) |

---

## Data sources

All input data are public and are not redistributed here.

| Data | Source |
|---|---|
| GWAS associations | NHGRI-EBI GWAS Catalog — https://www.ebi.ac.uk/gwas |
| Brain-cortex cis-eQTL | GTEx Portal v8, `Brain_Cortex.v8.signif_variant_gene_pairs.txt.gz` — https://gtexportal.org |
| TCGA expression and clinical data | UCSC Xena (TCGA-LGG, TCGA-GBM) — https://xenabrowser.net; NCI Genomic Data Commons |
| TCGA molecular annotations | TCGA pan-glioma table (Ceccarelli et al., *Cell* 2016), via `TCGAbiolinks::TCGAquery_subtype()` |
| TCGA copy number | UCSC Xena, `TCGA.LGG.sampleMap/Gistic2_CopyNumber_Gistic2_all_thresholded.by_genes` (*EGFR* amplification = +2; *CDKN2A/B* homozygous deletion = −2) |
| CGGA expression and clinical data | CGGA mRNAseq_693 — http://www.cgga.org.cn |
| Linkage disequilibrium | Ensembl REST API (GRCh38, 1000 Genomes phase 3 EUR) — https://rest.ensembl.org |

---

## Requirements

R ≥ 4.2 with the packages `survival`, `data.table`, `ggplot2`, `patchwork` and `TCGAbiolinks`. Script 08 also uses `flextable` and `officer`; the scripts 01–06 packages are listed in those scripts.

```r
install.packages(c("survival", "data.table", "ggplot2", "patchwork", "flextable", "officer"))
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install("TCGAbiolinks")
```

---

## Notes

- In script 10, `RUN_RANKING <- TRUE` reruns the genome-wide ranking (about 18,600 Cox models; several minutes). It is set to `FALSE` by default because the ranking result does not change between runs.
- Close any open PDF output before rerunning a script. If a PDF is locked by a viewer, the scripts save a copy named `*_new.pdf` and continue.
- Hazard ratios are reported per 1 SD of expression, standardized within each analysis set.

---

## Citation

If you use this code, please cite the article (details to be added after publication) and the Zenodo archive:

> Saputri A, Dwianingsih EK. HEATR3-glioma-eQTL-survival: R code for the HEATR3 glioma risk gene study. Zenodo. https://doi.org/10.5281/zenodo.24468649

## Contact

Ery Kus Dwianingsih — Department of Anatomical Pathology, Faculty of Medicine, Public Health and Nursing, Universitas Gadjah Mada, Yogyakarta, Indonesia — ery_malueka@ugm.ac.id
