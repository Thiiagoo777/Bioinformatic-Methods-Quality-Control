# Bioinformatic Methods — GWAS of Primary Open-Angle Glaucoma in a Brazilian Cohort

Step-by-step log (commands and scripts) of the genotype quality control, association testing, phasing and imputation performed for a genome-wide association study (GWAS) of primary open-angle glaucoma (POAG) in a Brazilian case–control sample.

## PhD Thesis

*Genome-wide association study (GWAS) for the identification of genetic variants related to the development of primary open-angle glaucoma in a sample of the Brazilian population*

- **Author:** Thiago Adalton Rosa Rodrigues, PhD candidate, Graduate Program in Medical Sciences, School of Medical Sciences (FCM), University of Campinas (UNICAMP), Brazil.
- **Supervisor:** Profa. Dra. Mônica Barbosa de Melo
- **Co-supervisor:** Prof. Dr. José Paulo Cabral de Vasconcellos
- **Co-supervisor:** Dra. Ana Carolina Lima Camargo 
- **Affiliation:** Laboratory of Human Genetics Studies (LEGH), Center for Molecular Biology and Genetic Engineering (CBMEG), UNICAMP, and the Brazilian Glaucoma Genetics Consortium (BRAGGC).

Illustrated version (figures, console outputs and screenshots of every step):
https://nice-loaf-d94.notion.site/Bioinformatic-Methods-Quality-Control-439f18b32cf78059b044ed4cdc68f7cf

## Contents

| Part | File | Scope |
|---|---|---|
| 1 | [docs/01_quality_control.md](docs/01_quality_control.md) | Per-individual and per-marker QC, steps 1–26 (sex check, missingness/heterozygosity, IBD, ancestry PCA, call-rate, differential missingness, MAF/HWE) |
| 2 | [docs/02_association_testing.md](docs/02_association_testing.md) | Allelic case–control test (PLINK `--assoc`) on raw and cleaned data; Manhattan plots in R |
| 3 | [docs/03_phasing_imputation.md](docs/03_phasing_imputation.md) | Per-chromosome phasing with SHAPEIT and imputation with IMPUTE2 against 1000 Genomes Phase 3; concatenation, filtering and conversion back to PLINK |

## Software

PLINK 1.9 · R (ggplot2, geneplotter, qqman) · Perl · EIGENSOFT `smartpca` · SHAPEIT v2 · IMPUTE2 · 1000 Genomes Phase 3 reference panel (b37)

## Reference protocol

The QC section follows: Anderson CA, Pettersson FH, Clarke GM, Cardon LR, Morris AP, Zondervan KT. *Data quality control in genetic case-control association studies.* Nature Protocols. 2010;5(9):1564–1573.
