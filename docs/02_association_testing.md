# 2. Association testing

> Figures, console outputs and screenshots for each step are in the [illustrated version of this log](https://nice-loaf-d94.notion.site/Bioinformatic-Methods-Quality-Control-439f18b32cf78059b044ed4cdc68f7cf).

**Purpose.** After the 26 QC steps, a first-pass case–control association test was run on both the raw and the cleaned datasets. The aim is twofold: (i) to confirm that the cleaned binary fileset is analysis-ready, and (ii) to show how QC changes the input of the association model. PLINK's `--assoc` performs, for each variant, a 1-degree-of-freedom allelic chi-square test comparing allele counts between cases and controls, and reports the allele frequency in cases and controls (F_A, F_U), the odds ratio (OR) and the asymptotic P-value. Because `--assoc` does not accept covariates, it is used here as a diagnostic, unadjusted scan; inference should rely on a regression model adjusted for population structure (e.g., `--logistic` with principal components as covariates).

### Original dataset (before quality control)

`plink --bfile poag_brazil_1729case_1735control_b37_fwd --assoc --allow-no-sex --out original_results`

Input: 694,577 variants and 3,464 individuals (1,729 cases and 1,735 controls); total genotyping rate = 0.99091. The `--allow-no-sex` flag is required because all samples have ambiguous sex in the .fam file (0 males, 0 females); without it, PLINK sets their phenotypes to missing. Results are written to `original_results.assoc`.

### Cleaned dataset (after quality control)

`plink --bfile clean-GWA-data --assoc --allow-no-sex --out clean_results`

Input: 477,460 variants and 2,982 individuals (1,509 cases and 1,473 controls); total genotyping rate = 0.997756. Results are written to `clean_results.assoc`.

**Impact of QC on the association input**

- Variants: 694,577 → 477,460 (217,117 removed; 31.3%).
- Individuals: 3,464 → 2,982 (482 removed: 220 cases and 262 controls).
- Total genotyping rate: 0.99091 → 0.997756.

Removing low-quality samples and markers limits spurious associations driven by genotyping artefacts, differential missingness, cryptic relatedness and ancestry outliers; therefore, the cleaned fileset (`clean-GWA-data`) is the one carried forward to phasing and imputation.

### Visualizing the results: Manhattan plots in R (qqman)

The `.assoc` files are imported into R and plotted with `qqman::manhattan()`, which places each variant along the genome (CHR, BP) on the x-axis and its −log10(P) on the y-axis. By default, qqman draws the suggestive (P = 1 × 10⁻⁵, blue line) and the genome-wide significance (P = 5 × 10⁻⁸, red line) thresholds, so that peaks crossing the red line can be prioritized for follow-up. Three versions of the plot were produced:

#### Code 1 – Original two-colour plot

Exports the association table (`gwas_results`) as a tab-delimited `.assoc` file and draws the standard Manhattan plot, with chromosomes alternating between two colours (`blue4` and `orange3`), first on screen and then into `manhattan_plot.png` (800 × 600 px) through the `png()`/`dev.off()` graphics device. Note that `gwas_results` must already be loaded in the R session, e.g., `gwas_results <- read.table("original_results.assoc", header = TRUE)`.

```bash
library(qqman)

setwd("C:/Users/<user>/Documents/step_2/batch3")

# Save as a .assoc file
write.table(gwas_results, "original_results.assoc", sep="\t", row.names=FALSE, quote=FALSE)

# Plot the Manhattan plot using qqman
manhattan(gwas_results, main="Manhattan Plot", col=c("blue4", "orange3"), 
          chrlabs=as.character(1:22))

# Save the Manhattan plot as a PNG file
png("manhattan_plot.png", width=800, height=600)
manhattan(gwas_results, main="Manhattan Plot", col=c("blue4", "orange3"), 
          chrlabs=as.character(1:22))
dev.off()
```

#### Code 2 – One colour per chromosome

Reads `results.assoc`, keeps only the autosomes (`CHR %in% 1:22`, so that the 22 labels passed to `chrlabs` match the chromosomes present in the data; sex-chromosome and mitochondrial codes 23–26 are dropped) and assigns a distinct colour to each chromosome from a 22-colour vector, which makes it easier to attribute each peak to its chromosome. The figure is saved as `manhattan_plot_colored.png` (800 × 600 px).

```bash
library(qqman)

# Definir o diretório de trabalho
setwd("C:/Users/<user>/Documents/step_2/batch3/MT/clean")

# Carregar os resultados do GWAS (arquivo clean_resultsgg.assoc)
gwas_results <- read.table("results.assoc", header=TRUE)

# Filtrar apenas os cromossomos de 1 a 22
gwas_results_clean <- subset(gwas_results, CHR %in% 1:22)

# Definir um vetor de cores para cada cromossomo
# Aqui estamos criando um vetor de cores colorido e distinto para cada cromossomo
colors <- c("#1f77b4", "#ff7f0e", "#2ca02c", "#d62728", "#9467bd", "#8c564b", 
            "#e377c2", "#7f7f7f", "#bcbd22", "#17becf", "#e41a1c", "#377eb8", 
            "#4daf4a", "#ff69b4", "#f781bf", "#a6cee3", "#1f78b4", "#b2df8a", 
            "#33a02c", "#fb9a99", "#e31a1c", "#fdbf6f")

# Plotar o gráfico Manhattan com cores para cada cromossomo
png("manhattan_plot_colored.png", width=800, height=600)
manhattan(gwas_results_clean, main="Manhattan Plot", col=colors, 
          chrlabs=as.character(1:22))
dev.off()
```

#### Code 3 – Blue gradient, high resolution

Applies the same autosome filter but builds a continuous 22-step palette, from dark navy (`#142F47`) to light blue (`#5AA9E6`), with `colorRampPalette()`, and exports a high-resolution figure suitable for publication (`manhattan_plot_blue_gradient.png`, 4000 × 3000 px at 300 dpi, ≈ 13.3 × 10 in), with enlarged points and axis text (`cex = 1.5`; `cex.axis` and `cex.lab = 1.2`). This script assumes that `qqman` is already loaded in the session (`library(qqman)`).

```bash
# Definir o diretório de trabalho
setwd("C:/Users/<user>/Documents/step_2/batch3/MT/clean")

# Carregar os resultados do GWAS (arquivo clean_resultsgg.assoc)
gwas_results <- read.table("results.assoc", header=TRUE)

# Filtrar apenas os cromossomos de 1 a 22
gwas_results_clean <- subset(gwas_results, CHR %in% 1:22)

# Criar uma paleta de cores contínua do azul escuro para o azul claro
color_palette <- colorRampPalette(c("#142F47", "#5AA9E6"))(22)

# Plotar o gráfico Manhattan com a escala contínua de azul
png("manhattan_plot_blue_gradient.png", width=4000, height=3000, res=300)
manhattan(gwas_results_clean, main="Manhattan Plot", col=color_palette, 
          chrlabs=as.character(1:22), cex=1.5, cex.axis=1.2, cex.lab=1.2)
dev.off()
```
