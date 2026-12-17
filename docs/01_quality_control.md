# 1. Quality control (steps 1–26)

> Figures, console outputs and screenshots for each step are in the [illustrated version of this log](https://nice-loaf-d94.notion.site/Bioinformatic-Methods-Quality-Control-439f18b32cf78059b044ed4cdc68f7cf).

Steps 1–2 (obtaining the input PED/MAP files and the supplementary scripts of the protocol) are documented as screenshots in the illustrated log.

We are going to use all these files as parameters for the following QC steps.

*Note that “lmiss-hist.Rscript” file is missing inside the supp data, the best option available is hosted in https://gitlab.icr.ac.uk/jamesc/gwas-qc/-/blob/master/Anderson_scripts/lmiss-hist.Rscript

### Creation of BED files

3 - Use Plink to create the BED, BIM and FAM files. type `‘plink --file raw-GWA-data --make-bed --out raw-GWA-data’` at the shell prompt.

▲ critical step BED files save the data in a more memory and time efficient manner (binary files) so facilitate the analysis of large-scale datasets9. PLINK creates a .log file (named raw-GWA-data.log) which details (amongst other information) the implemented commands, the number of cases and controls in the input files, any excluded data and the genotyping rate in the remaining data. This file is very useful for checking the software is successfully completing commands.

▲ critical step If genotypes are not available in PED file format GS2 and Plink both have functionality to read several other file formats and convert these into PED files (or even directly into BED files).

```bash
plink --file poag_brazil_1729case_1735control_b37_fwd --make-bed --out raw-GWA-data
```

### Identification of individuals with discordant sex information

**4 –** At the Unix prompt type **‘plink --bfile raw-GWA-data --check-sex –out raw-GWA-data’** to calculate the mean homozygosity rate across X chromosome markers for each individual in the study. Command options:

```bash
plink --bfile poag_brazil_1729case_1735control_b37_fwd --check-sex --out raw-GWA-data
```

**5 –** Produce a list of individuals with discordant sex data by typing **‘grep PROBLEM raw-GWA-data.sexcheck > raw-GWA-data.sexprobs’** and open the file to obtain the family ids (column 1) and individuals id (column 2) for these individuals. Column 3 gives the ascertained sex and column 4 denotes the sex according to the genotype data. When the homozygosity rate is more than 0.2 but less than 0.8 the genotype data is inconclusive regarding the sex of an individual and these are marked in column 4 with a 0.

```bash
grep PROBLEM raw-GWA-data.sexcheck > raw-GWA-data.sexprobs
```

**6 –** Report the IDs of individuals with discordant sex information to those who conducted sex phenotyping. Where the discrepancy cannot be resolved, add the family ID (FID) and individual ID (IID) of the samples to a file called ‘**fail-sexcheck-qc.txt**’ (one individual per line, tab delimited).

NOTE - The paper will not provide you any command to run. Get your own way!

```bash
grep PROBLEM raw-GWA-data.sexcheck | awk '{print $1 "\t" $2}' > fail-sexcheck-qc.txt
```

### Identification of individuals with elevated missing data rates or outlying heterozygosity rate

**7–** At the shell prompt type **‘plink --bfile raw-GWA-data --missing –out raw-GWA-data’** to create the files`raw-GWA-data.imiss` and `raw-GWA-data.lmiss`. The fourth column in the imiss file (N_MISS) gives the number of missing SNPs and the sixth column (F_MISS) gives the proportion of missing SNPs per individual.

```bash
plink --bfile poag_brazil_1729case_1735control_b37_fwd --missing --out raw-GWA-data
```

8 - At the shell prompt type **‘plink --bfile raw-GWA-data --het --out raw- GWA-data’** to create the file `raw-GWA-data.het` where the third column gives the observed number of homozygous genotypes [O(Hom)] and the fifth column gives the number of non-missing genotypes [N(NM)], per individual.

```bash
plink --bfile poag_brazil_1729case_1735control_b37_fwd --het --out raw-GWA-data
```

9 - Calculate the observed heterozygosity rate per individual using the formula `(N(NM) - O(Hom))/N(NM)`. Create a graph where the observed heterozygosity rate per individual is plotted on the x-axis and the proportion of missing SNPs per individuals is plotted on the y-axis. This can be done using standard software such as Excel or statistical packages such as SPSS. A script for calculating the heterozygosity rate and producing the graph using R has been supplied (imiss-vs-het.Rscript). Type **`‘R CMD BATCH imiss-vs-het.Rscript’`** at the unix prompt to run this script and create the graph `(raw-GWA-data.imiss-vs-het.pdf)`.

### Step 1 : Install

```bash
GGPLOT2 Installation
install.packages("ggplot2")

GENEPLOTTER Installation
To install this package, start R (version "4.4") and enter:

if (!require("BiocManager", quietly = TRUE))
    install.packages("BiocManager")

BiocManager::install("geneplotter")
```

### Step 2: Prepare the Data for R

```r
# Check the current working directory
getwd()
[1] "C:/Users/thiag/OneDrive/Documentos"

# Option 1: set the working directory explicitly
# Copy the full path of the folder that contains the PLINK output files
setwd("C:/Users/thiag/Documents/brasil-500/tt2_again") # Set the working directory
getwd()
[1] "C:/Users/thiag/Documents/brasil-500/tt2_again"

# Note: Windows copies paths with backslashes ("C:\Users\thiag\Documents\brasil-500\tt2_again").
# Replace each backslash (\) with a forward slash (/) before passing the path to setwd().

# Option 2: select a file interactively to retrieve its full path
file.choose() # Opens a file dialog and prints the path of the selected file

[1] C:\\Users\\thiag\\Documents\\brasil-500\\tt2_again\\raw-GWA-data.het
setwd("C:/Users/thiag/Documents/brasil-500/tt2_again")
getwd()
[1] "C:/Users/thiag/Documents/brasil-500/tt2_again"
```

### Step 3: Run the Script in RStudio

```r
library("ggplot2")

# Load per-individual missing genotype proportions
imiss = read.table("raw-GWA-data.imiss", header=TRUE)

# Load per-individual heterozygosity data
het = read.table("raw-GWA-data.het", header=TRUE)

# Merge by FID/IID to ensure correct alignment between the two files
merged <- merge(imiss, het, by=c("FID","IID"))
merged$logF_MISS <- log10(merged$F_MISS)
merged$meanHet <- (merged$N.NM. - merged$O.HOM.) / merged$N.NM.

# Load the required library
library("geneplotter")

# Compute point-density colours for the plot
colors <- densCols(merged$logF_MISS, merged$meanHet)

# Open a PDF device to save the plot
pdf("raw-GWA-data.imiss-vs-het.pdf")

# Draw the plot
plot(merged$logF_MISS, merged$meanHet, col=colors, xlim=c(-3,0), ylim=c(0,0.5), pch=20, xlab="Proportion of missing genotypes", ylab="Heterozygosity rate", axes=FALSE)

# Add the axes
axis(2, at=c(0,0.05,0.10,0.15,0.2,0.25,0.3,0.35,0.4,0.45,0.5), tick=TRUE)
axis(1, at=c(-3,-2,-1,0), labels=c(0.001, 0.01, 0.1, 1))

# Add reference lines (±3 SD, following Anderson et al., 2010)
abline(h=mean(merged$meanHet) - (3 * sd(merged$meanHet)), col="RED", lty=2)
abline(h=mean(merged$meanHet) + (3 * sd(merged$meanHet)), col="RED", lty=2)
abline(v=-1.522879, col="RED", lty=2)

# Close the PDF device
dev.off()

cat("Mean:", mean(merged$meanHet), "\n")
cat("SD:", sd(merged$meanHet), "\n")
cat("Lower (-3SD):", mean(merged$meanHet) - 3*sd(merged$meanHet), "\n")
cat("Upper (+3SD):", mean(merged$meanHet) + 3*sd(merged$meanHet), "\n")
```

10 - Examine the plot to decide reasonable thresholds at which to exclude individuals based on elevated missing or extreme heterozygosity. We chose to exclude all individuals with a genotype failure rate ≥0.03 (Fig 1, vertical dashed line) and/or heterozygosity rate ± 3 standard deviations from the mean (Fig 1, horizontal dashed lines). Add the family ID and individual ID of the 30 samples failing this QC to a file named `‘fail-imisshet-qc.txt’`.

At this point, plot your imiss.txt results like a CSV data into excel.

```r
log_threshold = log10(0.03)
het_threshold_low <- mean(het$meanHet) - (3 * sd(het$meanHet))
het_threshold_high <- mean(het$meanHet) + (3 * sd(het$meanHet))
fail_imisshet <- subset(het, het$meanHet < het_threshold_low | het$meanHet > het_threshold_high | imiss$logF_MISS >= log_threshold)
fail_samples <- head(fail_imisshet, 30)[, c("FID", "IID")]
write.table(fail_samples, "fail-imisshet-qc.txt", row.names=FALSE, col.names=FALSE, quote=FALSE)

NEW CODE - MERGED
log_threshold <- log10(0.03)
het_threshold_low <- mean(merged$meanHet) - (3 * sd(merged$meanHet))
het_threshold_high <- mean(merged$meanHet) + (3 * sd(merged$meanHet))

fail_imisshet <- subset(merged, meanHet < het_threshold_low | meanHet > het_threshold_high | logF_MISS >= log_threshold)

cat("Individuals failing QC:", nrow(fail_imisshet), "\n")

fail_samples <- fail_imisshet[, c("FID", "IID")]
write.table(fail_samples, "fail-imisshet-qc.txt", row.names=FALSE, col.names=FALSE, quote=FALSE, sep="\t")
```

### Identification of duplicated or related individuals

11 - To reduce the computational complexity the number of SNPs used to create the IBS matrix can be reduced by pruning the dataset so that no pair of SNPs (within a given number of base-pairs) has an r2 greater that a given threshold (typically 0.2). Given that our current dataset was simulated ignoring LD this step is not applicable, but a list of SNPs for inclusion in this step can be downloaded from http://www.well.ox.ac.uk/~carl/gwa/nature-protocols/raw-GWA-data.prune.in

▲ critical step - In real datasets where LD is present the data can be pruned bytyping at the shell prompt **‘`plink --file raw-GWA-data --exclude high-LD-regions.txt --range --indep-pairwise 50 5 0.2 --out raw-GWA-data’`** to create the file raw-GWA-data.prune.in, the list of SNPs to be kept in the analysis. This also excludes SNPs from extended regions of high LD listed in high-LD-regions.txt.

```bash
plink --bfile poag_brazil_1729case_1735control_b37_fwd --exclude range high-LD-regions.txt --indep-pairwise 50 5 0.2 --out raw-GWA-data
```

12 - Type **`‘plink --bfile raw-GWA-data –-extract raw-GWAdata.prune.in –-genome --out raw-GWA-data’`** at the shell prompt to generate pair-wise IBS for all pairs of individuals in the study based on the reduced marker set.

▲ critical step -  Because this step can take much time it is advised to prefix above command with the Unix command nohup to allow the command to continue running on the machine after user log out. Placing an ampersand (&) at the end of the command will free the Unix terminal for further use.

```bash
plink --bfile poag_brazil_1729case_1735control_b37_fwd --extract raw-GWA-data.prune.in --genome --out raw-GWA-data
```

13 - Type `‘perl run-IBD-QC.pl raw-GWA-data’` at the unix prompt to identify all pairs of individuals with an IBD > 0.185. The code looks at the individual call rates stored in raw-GWA-data.imiss and output the ids of the individual with the lowest callrate to `‘fail-IBD-QC.txt’` for subsequent removal.

```bash
perl run-IBD-QC.pl raw-GWA-data
```

### Identification of individuals of divergent ancestry
14 - This step is conducted by merging study genotypes to HapMap phase 3 data from four ethnic populations. The genotypes from the two studies must match for strand so not to introduce error. Because not all SNPs are required for this analysis the more difficult to align A→T and C→G SNPs can be omitted. To create a new bed file excluding from the GWA data those SNPs which do not feature in the genotype data of the four original HapMap populations (HM3 data) type ‘plink --bfile raw-GWAdata –-extract hapmap3r2_CEU.CHB.JPT.YRI.no-at-cg-snps.txt --make-bed --out raw-GWA-data.hapmap-snps’ at the unix prompt.

IMPORTANT (1) Before running the code, make sure to copy the file containing the list of SNPs to be included in the analysis, “hapmap3r2_CEU.CHB.JPT.YRI.no-at-cg-snps.txt”, from the article’s supplementary materials into the working directory.

```bash
plink --bfile poag_brazil_1729case_1735control_b37_fwd --extract hapmap3r2_CEU.CHB.JPT.YRI.no-at-cg-snps.txt --make-bed --out raw-GWA-data.hapmap-snps
```

15 -  Merge the raw-GWA-data.hapmap-snps files with the HapMap data and extract the pruned SNP set by typing **‘plink --bfile raw-GWA-data. hapmap-snps --bmerge hapmap3r2_CEU.CHB.JPT.YRI.founders.no-at-cg-snps.bed hapmap3r2_CEU.CHB.JPT.YRI.founders.no-at-cg-snps.bim hapmap3r2_CEU.CHB.JPT.YRI.founders.no-at-cg-snps.fam --extract raw-GWA-data.prune.in --make-bed --out raw-GWAdata. hapmap3r2.pruned’**.

▲ critical step It is likely that the merge will not complete and PLINK will terminate with the message ‘ERROR: Stopping due to mis-matching SNPs -- check +/− strand?’. Read raw-GWA-data.hapmap3r2.log to see this message. Because all A→T and C→G SNPs have been removed prior to undertaking this analysis all SNPs which are discordant for strand between the two data sets are listed in raw-GWA-data.hapmap3r2.pruned.missnp. To align the strands across the data sets and successfully complete the merge simply repeat step (i) including the command ‘--flip raw-GWA-data.hapmap3r2.pruned.missnp’ and then repeat (ii).

```bash
plink --bfile raw-GWA-data.hapmap-snps --bmerge hapmap3r2_CEU.CHB.JPT.YRI.founders.no-at-cg-snps.neww.bed hapmap3r2_CEU.CHB.JPT.YRI.founders.no-at-cg-snps.neww.bim hapmap3r2_CEU.CHB.JPT.YRI.founders.no-at-cg-snps.neww.fam --extract raw-GWA-data.prune.in --make-bed --out raw-GWA-data.hapmap3r2.pruned
```

Initially, there will be an error message indicating that some variants cannot be included in the "merge" step. 

*Give a different name to the new set of files

To proceed, the user must execute the following command AFTER the error message:

```bash
plink --noweb --allow-no-sex --bfile /mnt/c/Users/thiag/Documents/sec_dataset_poag/hapmap3r2_CEU.CHB.JPT.YRI.founders.no-at-cg-snps.new --exclude /mnt/c/Users/thiag/Documents/sec_dataset_poag/raw-GWA-data.hapmap3r2.pruned-merge.missnp --make-bed --out /mnt/c/Users/thiag/Documents/sec_dataset_poag/hapmap3r2_CEU.CHB.JPT.YRI.founders.no-at-cg-snps.neww
```

Then execute the same comand again, selecting the most recent pruned hapmap outputs:

```bash
plink --bfile raw-GWA-data.hapmap-snps --bmerge hapmap3r2_CEU.CHB.JPT.YRI.founders.no-at-cg-snps.neww.bed hapmap3r2_CEU.CHB.JPT.YRI.founders.no-at-cg-snps.neww.bim hapmap3r2_CEU.CHB.JPT.YRI.founders.no-at-cg-snps.neww.fam --extract raw-GWA-data.prune.in --make-bed --out raw-GWA-data.hapmap3r2.pruned --allow-no-sex
```

16 - Create a copy of the bim and fam files by typing ‘cp raw-GWAdata.hapmap3r2.pruned.bim raw-GWA-data.hapmap3r2.pruned.pedsnp’ followed by ‘cp raw-GWA-data.hapmap3r2.pruned.fam raw-GWAdata.hapmap3r2.pruned.pedind’ at the Unix prompt.

```bash
cp raw-GWA-data.hapmap3r2.pruned.bim raw-GWA-data.hapmap3r2.pruned.pedsnp

cp raw-GWA-data.hapmap3r2.pruned.fam raw-GWA-data.hapmap3r2.pruned.pedind
```

17 - conduct a principal components analysis on the merged data by typing ‘perl smartpca.perl -i raw-GWA-data.hapmap3r2.pruned.bed -a raw-WAdata.hapmap3r2.pruned.pedsnp-b raw-GWAdata.hapmap3r2.pruned.pedind -o raw-GWA-data.hapmap3r2.pruned.pca-p raw-GWA-data.hapmap3r2.pruned.plot -e raw-GWAdata.hapmap3r2.pruned.eval -l raw-GWA-data.hapmap3r2.pruned.log -k 2 -t 2 -w pca-populations.txt’. 

```bash
smartpca -i raw-GWA-data.hapmap3r2.pruned.bed -a raw-GWA-data.hapmap3r2.pruned.pedsnp -b raw-GWA-data.hapmap3r2.pruned.pedind -o raw-GWA-data.hapmap3r2.pruned.pca -p raw-GWA-data.hapmap3r2.pruned.plot -e raw-GWA-data.hapmap3r2.pruned.eval -l raw-GWA-data.hapmap3r2.pruned.log -k 2 -t 2 -w pca-populations.txt
```

18 - create a scatter diagram of the first two principal components, including all individuals in the file raw-GWA-data.hapmap3r2.pruned.pca.evec (the first and second principal components are columns 2 and 3 respectively). Use the data in column 4 to color the points according to sample origin. An R script for creating this plot (plot-pca-results.Rscript) has been provided (though any standard graphing software can be used).

```r
getwd()
data=read.table("raw-GWA-data.hapmap3r2.pruned.pca.evec",h=F,skip=1)
cont=which(data$V4=="Control")
case=which(data$V4=="Case")
CEU=which(data$V4=="3")
CHB=which(data$V4=="4")
JPT=which(data$V4=="5")
YRI=which(data$V4=="6")
pdf("pca-ancestry-plot.pdf")
plot(0,0,pch="",xlim=c(-0.1,0.1),ylim=c(-0.1,0.1),xlab="principal component 1", ylab="principal component 2")
points(data$V2[JPT],data$V3[JPT],pch=20,col="PURPLE")
points(data$V2[CHB],data$V3[CHB],pch=20,col="PURPLE")
points(data$V2[YRI],data$V3[YRI],pch=20,col="GREEN")
points(data$V2[CEU],data$V3[CEU],pch=20,col="RED")
par(cex=0.5)
points(data$V2[cont],data$V3[cont],pch="+",col="BLACK")
points(data$V2[case],data$V3[case],pch="+",col="BLACK")
abline(h=-0.072,col="gray32",lty=2)
dev.off()
```

BEFORE WITH GENERAL UNCLEANED DATA

CLEANED FILE

19 - Derive PC1 and PC2 thresholds so that only individuals who match the given ancestral population are included. For populations of European descent this will be either the CEU or TSI HapMap3 individuals. Here, we chose to exclude all individuals with a 2nd principal component score less than 0.072. Write the FID and IID of these individuals to a file called ‘fail-ancestry-QC.txt’. 

▲ critical step Choosing which thresholds to apply (and thus which individuals to remove) is not a straightforward process. The key is to remove those individuals with greatly divergent ancestry as these samples introduce the most bias to the study. Identification of more fine-scale ancestry can be conducted by using less divergent reference samples (for example, within Europe stratification could be identified using the CEU, TSI (Italian), GBR (British), FIN (Finnish) and IBS 

**At this point, it is crucial that you open your Excel file and export your "raw-GWA-data.hapmap3r2.pruned.pca.evec" file in CSV format. After exporting, you will notice that the data will not be ready for use. To address this, follow the steps below:**

1. **Split one column into four**: Create the columns labeled "FID", "IID", "PC1", and "PC2" based on the data.
2. **Replace periods with commas**: Ensure the correct decimal separator by replacing all periods (".") with commas (",").
3. **Plot the data**: Use a scatter plot to visualize the data points.
4. **Filter PC1 values**: First, sort the "PC1" values from smallest to largest. Identify and exclude any borderline values.
5. **Repeat for PC2**: Now, sort the "PC2" values from largest to smallest, and exclude the borderline values as well.
6. **Convert the scores**: Adjust any necessary scoring formats before moving on.
7. **Handle outliers**: Copy the outliers (those filtered out in the steps above) into a text file named `fail-ancestry-qc.txt`.
8. **Transfer the remaining individuals**: Finally, transfer the remaining individuals to a new `.evec` file, ensuring it is now free of any ethnic bias.

This process ensures that your data is cleaned of outliers and borderline cases, maintaining the integrity of your dataset for further analysis.

### Remove all individuals failing QC
20 - At the unix prompt type ‘cat fail-* | sort -k1 | uniq > fail-qcinds.txt’ to concatenate all the files listing individuals failing the previous QC steps into single file.

Important: leave the sex-check failure file (fail-sexcheck-qc.txt) out of this step; otherwise, an error will occur downstream, as it would exclude all individuals.

```bash
cat fail-* | sort -k1 | uniq > fail-qc-inds.txt
```

21 - The file fail-qc-inds.txt should now contain a list of unique individuals failing the previous QC steps. To remove these from the dataset type ‘plink --bfile raw-GWA-data --remove fail-qc-inds.txt --make-bed --out clean-inds-GWA-data’ at the unix prompt.

```bash
plink --bfile poag_brazil_1729case_1735control_b37_fwd --remove fail-qc-inds.txt --make-bed --out clean-inds-GWA-data
```

### Identify all markers with an excessive missing data rate

22 - To calculate the missing genotype rate for each marker type ‘plink --bfile clean-inds-GWA-data --missing --out clean-inds-GWA-data’. The results of this analysis can be found in clean-inds-GWA-data.lmiss. 

```bash
plink --bfile clean-inds-GWA-data --missing --out clean-inds-GWA-data
```

23 - Plot a histogram of the missing genotype rate to identify a threshold for extreme genotype failure rate. This can be done using the data in column five of the cleaninds-GWA-data.lmiss file and any standard statistical/graphing software package. A script for creating this histogram in R has been provided (lmiss-hist.Rscript). We chose to a call-rate threshold of 3% (these SNPs will be removed later in the protocol).

```bash
getwd()
setwd("C:/Users/thiag/Documents/new_analysis")

x = read.table(
  "clean-inds-GWA-data.lmiss",
  header=TRUE
)

ylabels = c(
  "0",
  "20K",
  "40K",
  "60K",
  "80K",
  "100K"
)

xlabels = c(
  "0.0001",
  "0.001",
  "0.01",
  "0.1",
  "1"
)

#par(mfrow=c(1,1))

pdf("lmiss_output")

hist(
  log10(x$F_MISS),
  axes=FALSE,
  xlim=c(-4,0),
  col="RED",
  ylab="Number of SNPs",
  xlab="Fraction of missing data",
  main="All SNPs",
  ylim=c(0,100000)
)

axis(
  side=2,
  labels=F
)

mtext(
  ylabels,
  side=2,
  las=2,
  at=c(
    0,
    20000,
    40000,
    60000,
    80000,
    100000
  ),
  line=1
)

axis(
  side=1,
  labels=FALSE
)

mtext(
  xlabels,
  side=1,
  at=c(
    -4,
    -3,
    -2,
    -1,
    0
  ),
  line=1
)

abline(
  v=log10(0.05),
  lty=2
)

dev.off()
```

### Test markers for different genotype call rates between cases and controls
24 - At the Unix prompt type ‘plink --bfile clean-inds-GWA-data --testmissing --out clean-inds-GWA-data’ to test all markers for differences in call rate between cases and controls. The output of this test can be found in clean-inds-GWA-data.missing.

NOTE: INSERT A “--ALLOW-NO-SEX” COMMAND TO WORK WITH COHORTS 100% AFFECTED BY THIS VARIABLE

```bash
plink --bfile clean-inds-GWA-data --test-missing --allow-no-sex --out clean-inds-GWA-data
```

25 - At the unix prompt type ‘perl run-diffmiss-qc.pl clean-inds-GWA-data’ to create a file called ‘fail-diffmiss-qc.txt’ which contains all SNPs with a significantly different (P<0.00001) missing data rate between cases and controls.

```bash
perl run-diffmiss-qc.pl clean-inds-GWA-data
```

### Remove all markers failing QC

26 - To remove poor SNPs from further analysis and create a clean GWA data file type ‘plink --bfile clean-inds-GWA-data --exclude fail-diffmiss-qc.txt –-maf 0.01 --geno 0.05 --hwe 0.00001 --make-bed --out clean-GWA-data’ at the Unix prompt. In addition to markers failing previous QC steps, those with a MAF<0.01 and a HWE P-value<0.00001 (in controls) are also removed.

```bash
plink --bfile clean-inds-GWA-data --exclude fail-diffmiss-qc.txt --maf 0.01 --geno 0.05 --hwe 0.00001 --make-bed --out clean-GWA-data
```
