# Bioinformatic Methods — GWAS of Primary Open-Angle Glaucoma in a Brazilian Cohort

Step-by-step log (commands and scripts) of the genotype quality control, association testing, phasing and imputation performed for a genome-wide association study (GWAS) of primary open-angle glaucoma (POAG) in a Brazilian case–control sample.

**Author:** Thiago Adalton Rosa Rodrigues — Laboratório de Estudos em Genética Humana (LEGH), CBMEG, Universidade Estadual de Campinas (UNICAMP), Brazil.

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

## Notes

- This repository contains commands and scripts only. **No genotype or phenotype data are distributed.**
- Local and server paths are kept as they were used; personal user names, server address and SSH key path were replaced by placeholders (`<user>`, `<server-ip>`, `<your_key>`).
- Some code comments are in Portuguese, as originally written.
