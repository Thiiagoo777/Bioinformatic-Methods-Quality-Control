# 3. Phasing (SHAPEIT) and imputation (IMPUTE2)

> Figures, console outputs and screenshots for each step are in the [illustrated version of this log](https://nice-loaf-d94.notion.site/Bioinformatic-Methods-Quality-Control-439f18b32cf78059b044ed4cdc68f7cf).

### After you complete the QC

First, the samples are loaded into the genotyping platform, which then processes them and outputs PED/MAP files (Genome Studio) containing both the molecular data and the descriptive information for each individual. From that point onward, you already have the necessary input to conduct the full set of 26 QC steps, sequentially excluding, at each stage, the samples that do not meet the analytical criteria. This progressive filtering process would ultimately lead to the generation of the final `clean-GWA-data` files.

Then, in a second stage, you download the 1000 Genomes reference alignment dataset using the command :

```bash
wget https://mathgen.stats.ox.ac.uk/impute/1000GP_Phase3.tgz
```

And then you extract the file

After that, you run:

```bash
plink --allow-no-sex --bfile clean-GWA-data --chr 22 --make-bed --out clean-GWA-data_chr22
```

Chromosome by chromosome, so that each autosome is processed separately in preparation for the downstream imputation workflow.

If that interpretation is correct, then by the end of these steps you would arrive at the following scenario:

At this point, if you try to run the next step without installing the SHAPEIT software, an error will occur:

### Shapeit2

### Shapeit 4

So, make sure that everything is settled for the next step.

After installing, you must run the following code:

```bash
shapeit --input-bed clean-GWA-data_chr22.bed  clean-GWA-data_chr22.bim  clean-GWA-data_chr22.fam --input-map genetic_map_chr22_combined_b37.txt --output-max gwas.phased.haps gwas.phased.sample
```

But remember, since we are covering chromosome 4, you must change the “22” interval to “4” from now on.

Also, remember to copy the reference panel for the same folder of the analysis

```bash
cp ./1000GP_Phase3/genetic_map_chr4_combined_b37.txt /mnt/projects/data/poag-br/new_analysis
```

After that, you will be able for running step 3

```bash
impute2 -use_prephased_g -m genetic_map_chr22_combined_b37.txt -h 1000GP_Phase3_chr22.hap -l 1000GP_Phase3_chr22.legend -known_haps_g gwas.phased.haps -int 20.4e6 20.5e6 -Ne 20000 -o gwas.phased.samples -phase 
```

### TROUBLESHOOTING

```bash
plink --allow-no-sex --bfile clean-GWA-data --chr 4 --make-bed --out clean-GWA-data_chr4
```

```bash
shapeit --input-bed clean-GWA-data_chr4.bed clean-GWA-data_chr4.bim clean-GWA-data_chr4.fam --input -map genetic_map_chr4_combined_b37.txt --output-max gwas.phased.haps gwas.phased.sample
```

```bash
plink --bfile clean-GWA-data --maf 0.01 --missing --out clean-GWA-data_missing
```

```bash
awk 'NR > 1 && $6 > 0.05 {print $1, $2}' clean-GWA-data_missing.imiss > remove_high_missing.txt
```

```bash
wc -l remove_high_missing.txt
```

```bash
plink --bfile clean-GWA-data --remove remove_high_missing.txt --make-bed --out clean-GWA-data_nomiss
```

Try this approach instead, as it worked this way. Something was probably generated incorrectly in the step above.

```bash
plink \
  --allow-no-sex \
  --bfile clean-GWA-data_nomiss \
  --chr 4 \
  --make-bed \
  --out clean-GWA-data_chr4_nomiss
  
  
  
  ls -lh clean-GWA-data_chr4_nomiss.bed clean-GWA-data_chr4_nomiss.bim clean-GWA-data_chr4_nomiss.fam
  
  
  
  nohup shapeit \
  --input-bed clean-GWA-data_chr4_nomiss.bed clean-GWA-data_chr4_nomiss.bim clean-GWA-data_chr4_nomiss.fam \
  --input-map genetic_map_chr4_combined_b37.txt \
  --output-max clean-GWA-data_chr4_nomiss.phased.haps clean-GWA-data_chr4_nomiss.phased.sample \
  > shapeit_chr4_nomiss.log 2>&1 &
  
  
  
  ps -u "$USER" | grep '[s]hapeit'
```

With this, in principle, the SHAPEIT phasing step is complete.

### IMPUTE2

To run only one chunk at a time, use the following code:

```bash
nohup impute2 \
  -use_prephased_g \
  -m genetic_map_chr4_combined_b37.txt \
  -h 1000GP_Phase3_chr4.hap.gz \
  -l 1000GP_Phase3_chr4.legend.gz \
  -known_haps_g clean-GWA-data_chr4_nomiss.phased.haps \
  -int 1 5000000 \
  -Ne 20000 \
  -o impute2_chr4_1_5000000 \
  -phase \
  > impute2_chr4_1_5000000.log 2>&1 &
```

To check:

```bash
ps aux | grep impute2
```

Now, if you want to run a large set of chunks at once, use:

```bash
mkdir -p /mnt/projects/data/poag-br/new_analysis/new_chr4/impute2_chr4/logs

impute2 \
-use_prephased_g \
-m /mnt/projects/data/poag-br/new_analysis/new_chr4/genetic_map_chr4_combined_b37.txt \
-h /mnt/projects/data/poag-br/new_analysis/new_chr4/1000GP_Phase3_chr4.hap.gz \
-l /mnt/projects/data/poag-br/new_analysis/new_chr4/1000GP_Phase3_chr4.legend.gz \
-known_haps_g /mnt/projects/data/poag-br/new_analysis/new_chr4/clean-GWA-data_chr4_nomiss.phased.haps \
-int 1 1000000 \
-Ne 20000 \
-o /mnt/projects/data/poag-br/new_analysis/new_chr4/impute2_chr4/impute2_chr4_test_1_1000000 \
-phase \
> /mnt/projects/data/poag-br/new_analysis/new_chr4/impute2_chr4/logs/impute2_chr4_test_1_1000000.log 2>&1
```

To check whether the job is running properly, open a second terminal session on the server and run:

```bash
# Confirm that IMPUTE2 is running:
ps -u "$USER" -f | grep -E '[i]mpute2'

tail -n 40 /mnt/projects/data/poag-br/new_analysis/new_chr4/impute2_chr4/logs/impute2_chr4_test_1_1000000.log

# Check the log for errors:
grep -iE "error|failed|killed|cannot|not found|abort|exception" /mnt/projects/data/poag-br/new_analysis/new_chr4/impute2_chr4/logs/impute2_chr4_test_1_1000000.log

# List the output files that were created:
ls -lh /mnt/projects/data/poag-br/new_analysis/new_chr4/impute2_chr4/impute2_chr4_test_1_1000000*

# Expected output files:
impute2_chr4_test_1_1000000
impute2_chr4_test_1_1000000_info
impute2_chr4_test_1_1000000_info_by_sample
impute2_chr4_test_1_1000000_summary
impute2_chr4_test_1_1000000_warnings
impute2_chr4_test_1_1000000_haps
impute2_chr4_test_1_1000000_allele_probs

```

Imputed variants with an IMPUTE2 INFO score < 0.8 are filtered out downstream.

Then, at the end, concatenate everything using the code:

```bash
# Updated version: imputation in 1-Mb chunks

nohup bash -c '
CHR=4
PART=4
CHR_START=115577139
CHR_END=116577138
CHUNK=1000000

BASE=/mnt/projects/data/poag-br/new_analysis/new_chr4
OUTDIR=$BASE/impute2_chr4
LOGDIR=$OUTDIR/logs

mkdir -p "$OUTDIR" "$LOGDIR"

for START in $(seq $CHR_START $CHUNK $CHR_END); do
    END=$((START + CHUNK - 1))

    if [ $END -gt $CHR_END ]; then
        END=$CHR_END
    fi

    echo "Running chr${CHR} part ${PART}: ${START}-${END} at $(date)"

    impute2 \
    -use_prephased_g \
    -m "$BASE/genetic_map_chr4_combined_b37.txt" \
    -h "$BASE/1000GP_Phase3_chr4.hap.gz" \
    -l "$BASE/1000GP_Phase3_chr4.legend.gz" \
    -known_haps_g "$BASE/clean-GWA-data_chr4_nomiss.phased.haps" \
    -int ${START} ${END} \
    -Ne 20000 \
    -o "$OUTDIR/impute2_chr4_part${PART}_${START}_${END}" \
    -phase \
    > "$LOGDIR/impute2_chr4_part${PART}_${START}_${END}.log" 2>&1

    echo "Finished chr${CHR} part ${PART}: ${START}-${END} at $(date)"
done

echo "Finished chr4 imputation - part ${PART} at $(date)"
' > /mnt/projects/data/poag-br/new_analysis/new_chr4/impute2_chr4/logs/nohup_impute2_chr4_part4.log 2>&1 &
```

To confirm that the code finished correctly:

```bash
ps -u "$USER" -f | grep -E '[i]mpute2|bash -c|nohup'

# Count the completed chunks
find /mnt/projects/data/poag-br/new_analysis/new_chr4/impute2_chr4 \
-maxdepth 1 -type f -regextype posix-extended \
-regex '.*/impute2_chr4_[0-9]+_[0-9]+_summary$' | wc -l

# Expected: 192

# Inspect the last chunk
ls -lh /mnt/projects/data/poag-br/new_analysis/new_chr4/impute2_chr4/impute2_chr4_191000001_191154276*

# If the last chunk exists, confirm that no log reports an error:
grep -iE "error|failed|killed|cannot|not found|abort|exception" /mnt/projects/data/poag-br/new_analysis/new_chr4/impute2_chr4/logs/impute2_chr4_*.log
```

If everything went well, proceed to:

```bash
# Post-imputation workflow (working version)
cd /mnt/projects/data/poag-br/new_analysis/new_chr4/impute2_chr4 || exit 1

mkdir -p logs_postimputation

cat > run_chr4_convert_then_info_exclude.sh <<'BASH'
#!/usr/bin/env bash
set -euo pipefail

GEN="chr4.impute2"
INFO="chr4.impute2_info"
RAW_OUT="chr4_imputed_raw"
FINAL_OUT="chr4_imputed_INFO08"
EXCLUDE_LIST="chr4_INFOlt08.exclude"

echo "Starting chr4 full conversion to PLINK at $(date)"

if [ ! -s "$GEN" ]; then
  echo "ERROR: $GEN not found."
  exit 1
fi

if [ ! -s "$INFO" ]; then
  echo "ERROR: $INFO not found."
  exit 1
fi

SAMPLE="../clean-GWA-data_chr4.phased.sample"

if [ ! -s "$SAMPLE" ]; then
  SAMPLE=$(find /mnt/projects/data/poag-br/new_analysis/new_chr4 -type f -name "*.sample" | grep -E "clean-GWA-data_chr4|chr4.*phased|phased.sample" | head -n 1 || true)
fi

if [ -z "${SAMPLE:-}" ] || [ ! -s "$SAMPLE" ]; then
  echo "ERROR: sample file not found. Please locate clean-GWA-data_chr4.phased.sample manually."
  exit 1
fi

echo "Using sample file: $SAMPLE"

echo "Step 1: Converting full imputation file to PLINK format without INFO filtering"

plink \
  --allow-no-sex \
  --gen "$GEN" \
  --sample "$SAMPLE" \
  --oxford-single-chr 4 \
  --hard-call-threshold 0.1 \
  --make-bed \
  --out "$RAW_OUT"

echo "Raw PLINK conversion finished."
echo "Raw variants in ${RAW_OUT}.bim:"
wc -l "${RAW_OUT}.bim"

echo "Step 2: Creating exclude list for variants with INFO < 0.8, matching IDs against ${RAW_OUT}.bim"

awk '
NR==FNR {
  bim[$2]=1
  next
}
FNR==1 {
  info=snp=rs=0
  for(i=1;i<=NF;i++){
    h=tolower($i)
    if(h=="info") info=i
    if(h=="snp_id" || h=="snpid") snp=i
    if(h=="rs_id" || h=="rsid") rs=i
  }
  if(info==0){
    print "ERROR: INFO column not found in chr4.impute2_info" > "/dev/stderr"
    exit 1
  }
  if(snp==0) snp=1
  if(rs==0) rs=2
  next
}
($info+0)<0.8 {
  if(($snp in bim)) print $snp
  else if(($rs in bim)) print $rs
}
' "${RAW_OUT}.bim" "$INFO" | sort -u > "$EXCLUDE_LIST"

echo "Variants to exclude based on INFO < 0.8:"
wc -l "$EXCLUDE_LIST"

if [ ! -s "$EXCLUDE_LIST" ]; then
  echo "ERROR: exclude list is empty. Variant IDs in chr4.impute2_info may not match PLINK .bim IDs."
  exit 1
fi

echo "Step 3: Removing INFO < 0.8 variants using PLINK --exclude"

plink \
  --allow-no-sex \
  --bfile "$RAW_OUT" \
  --exclude "$EXCLUDE_LIST" \
  --make-bed \
  --out "$FINAL_OUT"

echo "Final INFO >= 0.8 PLINK dataset generated:"
ls -lh "${FINAL_OUT}.bed" "${FINAL_OUT}.bim" "${FINAL_OUT}.fam"

echo "Final variant count:"
wc -l "${FINAL_OUT}.bim"

echo "Finished at $(date)"
BASH

chmod +x run_chr4_convert_then_info_exclude.sh

nohup ./run_chr4_convert_then_info_exclude.sh > logs_postimputation/nohup_chr4_convert_then_INFO08_exclude.log 2>&1 &

tail -f logs_postimputation/nohup_chr4_convert_then_INFO08_exclude.log
```

### New analysis with “-filt_rules_l 'AFR<0.001’”

```bash
mkdir -p /mnt/projects/data/poag-br/new_analysis/new_chr4/second_batch_impute2_analysis

cd /mnt/projects/data/poag-br/new_analysis/new_chr4/second_batch_impute2_analysis

mkdir -p impute2_chr4_AFR0001 logs

cat > run_chr4_second_batch_AFR0001.sh << 'EOF'
#!/bin/bash

CHR=4
CHR_START=1
CHR_END=191154276
CHUNK=1000000

BASE=/mnt/projects/data/poag-br/new_analysis/new_chr4
ANALYSISDIR=$BASE/second_batch_impute2_analysis
OUTDIR=$ANALYSISDIR/impute2_chr4_AFR0001
LOGDIR=$ANALYSISDIR/logs

mkdir -p "$OUTDIR" "$LOGDIR"

echo "Starting second batch chr4 imputation with AFR<0.001 at $(date)"
echo "Analysis directory: $ANALYSISDIR"
echo "Output directory: $OUTDIR"
echo "Log directory: $LOGDIR"

for START in $(seq $CHR_START $CHUNK $CHR_END); do
    END=$((START + CHUNK - 1))

    if [ $END -gt $CHR_END ]; then
        END=$CHR_END
    fi

    echo "Running chr${CHR}: ${START}-${END} at $(date)"

    impute2 \
    -use_prephased_g \
    -m "$BASE/genetic_map_chr4_combined_b37.txt" \
    -h "$BASE/1000GP_Phase3_chr4.hap.gz" \
    -l "$BASE/1000GP_Phase3_chr4.legend.gz" \
    -filt_rules_l "AFR<0.001" \
    -known_haps_g "$BASE/clean-GWA-data_chr4_nomiss.phased.haps" \
    -int ${START} ${END} \
    -Ne 20000 \
    -o "$OUTDIR/impute2_chr4_${START}_${END}_AFR0001" \
    -phase \
    > "$LOGDIR/impute2_chr4_${START}_${END}_AFR0001.log" 2>&1

    echo "Finished chr${CHR}: ${START}-${END} at $(date)"
done

echo "Finished full chr4 second batch imputation with AFR<0.001 at $(date)"
EOF

chmod +x run_chr4_second_batch_AFR0001.sh

nohup ./run_chr4_second_batch_AFR0001.sh > nohup_chr4_second_batch_AFR0001_full.log 2>&1 &
```

Now concatenate using:

```bash
cd /mnt/projects/data/poag-br/new_analysis/new_chr4/second_batch_impute2_analysis

OUT=merged_plink/chr4_AFR0001_merged

# Ensure that previous output files are not reused
rm -f ${OUT}.gen ${OUT}.info

# Concatenate GEN files in genomic order
while read f; do
    cat "$f" >> ${OUT}.gen
done < gen_files.txt

# Concatenate INFO files, keeping only the first header
first=1
while read f; do
    if [ $first -eq 1 ]; then
        cat "$f" >> ${OUT}.info
        first=0
    else
        tail -n +2 "$f" >> ${OUT}.info
    fi
done < info_files.txt

# Check the result
wc -l ${OUT}.gen ${OUT}.info
head ${OUT}.info
tail ${OUT}.info
```

Then check:

```bash
GEN_N=$(wc -l < ${OUT}.gen)
INFO_N=$(($(wc -l < ${OUT}.info) - 1))

echo "GEN variants:  $GEN_N"
echo "INFO variants: $INFO_N"

if [ "$GEN_N" -eq "$INFO_N" ]; then
    echo "OK: GEN and INFO variant counts match."
else
    echo "WARNING: GEN and INFO variant counts do not match."
fi
```

### Convert to PLINK format

```bash
cd /mnt/projects/data/poag-br/new_analysis/new_chr4/second_batch_impute2_analysis || exit 1

mkdir -p logs_postimputation

cat > run_chr4_AFR0001_convert_then_info_exclude.sh <<'BASH'
#!/usr/bin/env bash
set -euo pipefail

BASE=/mnt/projects/data/poag-br/new_analysis/new_chr4
ANALYSISDIR=$BASE/second_batch_impute2_analysis

GEN="$ANALYSISDIR/merged_plink/chr4_AFR0001_merged.gen"
INFO="$ANALYSISDIR/merged_plink/chr4_AFR0001_merged.info"

RAW_OUT="$ANALYSISDIR/merged_plink/chr4_AFR0001_imputed_raw"
FINAL_OUT="$ANALYSISDIR/merged_plink/chr4_AFR0001_imputed_INFO08"
EXCLUDE_LIST="$ANALYSISDIR/merged_plink/chr4_AFR0001_INFOlt08.exclude"

echo "Starting chr4 AFR<0.001 full conversion to PLINK at $(date)"

if [ ! -s "$GEN" ]; then
  echo "ERROR: $GEN not found."
  echo "You must concatenate the GEN chunks first."
  exit 1
fi

if [ ! -s "$INFO" ]; then
  echo "ERROR: $INFO not found."
  echo "You must concatenate the INFO chunks first."
  exit 1
fi

SAMPLE="$BASE/clean-GWA-data_chr4_nomiss.phased.sample"

if [ ! -s "$SAMPLE" ]; then
  SAMPLE=$(find "$BASE" -type f -name "*.sample" | grep -E "clean-GWA-data_chr4|chr4.*phased|phased.sample" | head -n 1 || true)
fi

if [ -z "${SAMPLE:-}" ] || [ ! -s "$SAMPLE" ]; then
  echo "ERROR: sample file not found. Please locate the phased sample file manually."
  exit 1
fi

echo "Using GEN file: $GEN"
echo "Using INFO file: $INFO"
echo "Using sample file: $SAMPLE"

echo "Checking GEN and INFO variant counts"

GEN_N=$(wc -l < "$GEN")
INFO_N=$(($(wc -l < "$INFO") - 1))

echo "GEN variants:  $GEN_N"
echo "INFO variants: $INFO_N"

if [ "$GEN_N" -ne "$INFO_N" ]; then
  echo "ERROR: GEN and INFO variant counts do not match."
  exit 1
fi

echo "Step 1: Converting full imputation file to PLINK format without INFO filtering"

plink \
  --allow-no-sex \
  --gen "$GEN" \
  --sample "$SAMPLE" \
  --oxford-single-chr 4 \
  --hard-call-threshold 0.1 \
  --make-bed \
  --out "$RAW_OUT"

echo "Raw PLINK conversion finished."
echo "Raw variants in ${RAW_OUT}.bim:"
wc -l "${RAW_OUT}.bim"

echo "Step 2: Creating exclude list for variants with INFO < 0.8, matching IDs against ${RAW_OUT}.bim"

awk '
NR==FNR {
  bim[$2]=1
  next
}
FNR==1 {
  info=snp=rs=0
  for(i=1;i<=NF;i++){
    h=tolower($i)
    if(h=="info") info=i
    if(h=="snp_id" || h=="snpid") snp=i
    if(h=="rs_id" || h=="rsid") rs=i
  }
  if(info==0){
    print "ERROR: INFO column not found in INFO file" > "/dev/stderr"
    exit 1
  }
  if(snp==0) snp=1
  if(rs==0) rs=2
  next
}
($info+0)<0.8 {
  if(($snp in bim)) print $snp
  else if(($rs in bim)) print $rs
}
' "${RAW_OUT}.bim" "$INFO" | sort -u > "$EXCLUDE_LIST"

echo "Variants to exclude based on INFO < 0.8:"
wc -l "$EXCLUDE_LIST"

if [ ! -s "$EXCLUDE_LIST" ]; then
  echo "WARNING: exclude list is empty."
  echo "This may mean all variants have INFO >= 0.8, or that INFO IDs do not match PLINK .bim IDs."
fi

echo "Step 3: Removing INFO < 0.8 variants using PLINK --exclude"

plink \
  --allow-no-sex \
  --bfile "$RAW_OUT" \
  --exclude "$EXCLUDE_LIST" \
  --make-bed \
  --out "$FINAL_OUT"

echo "Final INFO >= 0.8 PLINK dataset generated:"
ls -lh "${FINAL_OUT}.bed" "${FINAL_OUT}.bim" "${FINAL_OUT}.fam"

echo "Final variant count:"
wc -l "${FINAL_OUT}.bim"

echo "Finished at $(date)"
BASH

chmod +x run_chr4_AFR0001_convert_then_info_exclude.sh

nohup ./run_chr4_AFR0001_convert_then_info_exclude.sh > logs_postimputation/nohup_chr4_AFR0001_convert_then_INFO08_exclude.log 2>&1 &

tail -f logs_postimputation/nohup_chr4_AFR0001_convert_then_INFO08_exclude.log
```

This code combines all of the above into a single script: after the imputation step, it concatenates the output and converts it into PLINK files.

```bash
cd /mnt/projects/data/poag-br/new_analysis/new_chr4/second_batch_impute2_analysis || exit 1

mkdir -p merged_plink logs_postimputation

cat > run_chr4_AFR0001_concat_convert_INFO08.sh <<'BASH'
#!/usr/bin/env bash
set -euo pipefail

BASE=/mnt/projects/data/poag-br/new_analysis/new_chr4
ANALYSISDIR=$BASE/second_batch_impute2_analysis
IMPDIR=$ANALYSISDIR/impute2_chr4_AFR0001
LOGDIR=$ANALYSISDIR/logs
MERGEDIR=$ANALYSISDIR/merged_plink

CHR=4
CHR_START=1
CHR_END=191154276
CHUNK=1000000

OUT=$MERGEDIR/chr4_AFR0001_merged

GEN=${OUT}.gen
INFO=${OUT}.info

RAW_OUT=$MERGEDIR/chr4_AFR0001_imputed_raw
FINAL_OUT=$MERGEDIR/chr4_AFR0001_imputed_INFO08
EXCLUDE_LIST=$MERGEDIR/chr4_AFR0001_INFOlt08.exclude

GEN_LIST=$ANALYSISDIR/gen_files.txt
INFO_LIST=$ANALYSISDIR/info_files.txt
NO_SNP_LIST=$ANALYSISDIR/no_snp_chunks.txt
MISSING_LIST=$ANALYSISDIR/unexplained_missing_chunks.txt

mkdir -p "$MERGEDIR"

echo "Starting chr4 AFR<0.001 post-imputation pipeline at $(date)"
echo "Analysis directory: $ANALYSISDIR"

echo "Step 1: Rebuilding ordered GEN/INFO file lists"

rm -f "$GEN_LIST" "$INFO_LIST" "$NO_SNP_LIST" "$MISSING_LIST"

for START in $(seq $CHR_START $CHUNK $CHR_END); do
    END=$((START + CHUNK - 1))

    if [ $END -gt $CHR_END ]; then
        END=$CHR_END
    fi

    PREFIX="$IMPDIR/impute2_chr4_${START}_${END}_AFR0001"
    LOG1="$LOGDIR/impute2_chr4_${START}_${END}_AFR0001.log"
    LOG2="$LOGDIR/rerun_impute2_chr4_${START}_${END}_AFR0001.log"

    if [ -s "$PREFIX" ] && [ -s "${PREFIX}_info" ]; then
        echo "$PREFIX" >> "$GEN_LIST"
        echo "${PREFIX}_info" >> "$INFO_LIST"

    elif grep -q "There are no SNPs in the imputation interval" "$LOG1" 2>/dev/null || \
         grep -q "There are no SNPs in the imputation interval" "$LOG2" 2>/dev/null; then
        echo "${START}-${END}" >> "$NO_SNP_LIST"

    else
        echo "${START}-${END}" >> "$MISSING_LIST"
    fi
done

echo "GEN files to concatenate:"
wc -l "$GEN_LIST"

echo "INFO files to concatenate:"
wc -l "$INFO_LIST"

echo "No-SNP chunks:"
cat "$NO_SNP_LIST" 2>/dev/null || true

echo "Unexplained missing chunks:"
cat "$MISSING_LIST" 2>/dev/null || true

if [ -s "$MISSING_LIST" ]; then
    echo "ERROR: There are unexplained missing chunks. Stop."
    exit 1
fi

echo "Step 2: Removing any partial previous merged files"

rm -f "$GEN" "$INFO"

echo "Step 3: Concatenating GEN files at $(date)"

while read f; do
    cat "$f" >> "$GEN"
done < "$GEN_LIST"

echo "GEN concatenation finished at $(date)"

echo "Step 4: Concatenating INFO files at $(date)"

first=1
while read f; do
    if [ $first -eq 1 ]; then
        cat "$f" >> "$INFO"
        first=0
    else
        tail -n +2 "$f" >> "$INFO"
    fi
done < "$INFO_LIST"

echo "INFO concatenation finished at $(date)"

echo "Step 5: Checking GEN and INFO variant counts"

GEN_N=$(wc -l < "$GEN")
INFO_N=$(($(wc -l < "$INFO") - 1))

echo "GEN variants:  $GEN_N"
echo "INFO variants: $INFO_N"

if [ "$GEN_N" -ne "$INFO_N" ]; then
    echo "ERROR: GEN and INFO variant counts do not match."
    exit 1
fi

echo "OK: GEN and INFO variant counts match."

echo "Merged files:"
ls -lh "$GEN" "$INFO"

echo "Step 6: Locating sample file"

SAMPLE="$BASE/clean-GWA-data_chr4_nomiss.phased.sample"

if [ ! -s "$SAMPLE" ]; then
    SAMPLE=$(find "$BASE" -type f -name "*.sample" | grep -E "clean-GWA-data_chr4|chr4.*phased|phased.sample" | head -n 1 || true)
fi

if [ -z "${SAMPLE:-}" ] || [ ! -s "$SAMPLE" ]; then
    echo "ERROR: sample file not found. Please locate the phased sample file manually."
    exit 1
fi

echo "Using sample file: $SAMPLE"

echo "Step 7: Converting full imputation file to PLINK format without INFO filtering"

plink \
  --allow-no-sex \
  --gen "$GEN" \
  --sample "$SAMPLE" \
  --oxford-single-chr 4 \
  --hard-call-threshold 0.1 \
  --make-bed \
  --out "$RAW_OUT"

echo "Raw PLINK conversion finished."
echo "Raw variants in ${RAW_OUT}.bim:"
wc -l "${RAW_OUT}.bim"

echo "Step 8: Creating exclude list for variants with INFO < 0.8"

awk '
NR==FNR {
  bim[$2]=1
  next
}
FNR==1 {
  info=snp=rs=0
  for(i=1;i<=NF;i++){
    h=tolower($i)
    if(h=="info") info=i
    if(h=="snp_id" || h=="snpid") snp=i
    if(h=="rs_id" || h=="rsid") rs=i
  }
  if(info==0){
    print "ERROR: INFO column not found in INFO file" > "/dev/stderr"
    exit 1
  }
  if(snp==0) snp=1
  if(rs==0) rs=2
  next
}
($info+0)<0.8 {
  if(($snp in bim)) print $snp
  else if(($rs in bim)) print $rs
}
' "${RAW_OUT}.bim" "$INFO" | sort -u > "$EXCLUDE_LIST"

echo "Variants to exclude based on INFO < 0.8:"
wc -l "$EXCLUDE_LIST"

echo "Step 9: Removing INFO < 0.8 variants using PLINK --exclude"

plink \
  --allow-no-sex \
  --bfile "$RAW_OUT" \
  --exclude "$EXCLUDE_LIST" \
  --make-bed \
  --out "$FINAL_OUT"

echo "Final INFO >= 0.8 PLINK dataset generated:"
ls -lh "${FINAL_OUT}.bed" "${FINAL_OUT}.bim" "${FINAL_OUT}.fam"

echo "Final variant count:"
wc -l "${FINAL_OUT}.bim"

echo "Finished full chr4 AFR<0.001 post-imputation pipeline at $(date)"
BASH

chmod +x run_chr4_AFR0001_concat_convert_INFO08.sh

nohup ./run_chr4_AFR0001_concat_convert_INFO08.sh > logs_postimputation/nohup_chr4_AFR0001_concat_convert_INFO08.log 2>&1 &

tail -f logs_postimputation/nohup_chr4_AFR0001_concat_convert_INFO08.log
```

Then, this code runs everything needed up to the P-value analysis of the marker variant rs59892895.

```bash
cd /mnt/projects/data/poag-br/new_analysis/new_chr4/second_batch_impute2_analysis/merged_plink || exit 1

mkdir -p assoc_chr4_AFR0001_INFO08 logs_postassociation

cat > run_chr4_AFR0001_assoc_rs59892895_only.sh <<'BASH'
#!/usr/bin/env bash
set -euo pipefail

WORKDIR=/mnt/projects/data/poag-br/new_analysis/new_chr4/second_batch_impute2_analysis/merged_plink
BASE=/mnt/projects/data/poag-br/new_analysis/new_chr4

INPUT_BFILE=$WORKDIR/chr4_AFR0001_imputed_INFO08
PHENO_SOURCE=$BASE/clean-GWA-data_chr4_nomiss.fam
PHENO_FILE=$WORKDIR/phenotype_chr4_nomiss.txt
PHENO_BFILE=$WORKDIR/chr4_AFR0001_imputed_INFO08_pheno

COVAR=$BASE/impute2_chr4/covar_PC1_PC3.txt

ASSOCDIR=$WORKDIR/assoc_chr4_AFR0001_INFO08
ASSOC_OUT=$ASSOCDIR/chr4_AFR0001_POAG_logistic_INFO08_PC1_PC3

TARGET=rs59892895
TARGET_RESULT=$WORKDIR/rs59892895_AFR0001_INFO08_PC1_PC3_result.txt
TARGET_SUMMARY=$WORKDIR/rs59892895_AFR0001_INFO08_PC1_PC3_summary.txt

mkdir -p "$ASSOCDIR"

echo "Starting phenotype correction + PC1-PC3 logistic association for $TARGET at $(date)"
cd "$WORKDIR"

echo ""
echo "Step 1: Checking input dataset"

for ext in bed bim fam; do
    if [ ! -s "${INPUT_BFILE}.${ext}" ]; then
        echo "ERROR: Missing ${INPUT_BFILE}.${ext}"
        exit 1
    fi
done

ls -lh "${INPUT_BFILE}.bed" "${INPUT_BFILE}.bim" "${INPUT_BFILE}.fam"

echo ""
echo "Step 2: Creating phenotype file from original chr4 nomiss FAM"

if [ ! -s "$PHENO_SOURCE" ]; then
    echo "ERROR: phenotype source not found: $PHENO_SOURCE"
    exit 1
fi

awk '{print $1, $2, $6}' "$PHENO_SOURCE" > "$PHENO_FILE"

echo "Phenotype distribution in source:"
awk '{print $6}' "$PHENO_SOURCE" | sort | uniq -c

echo ""
echo "Step 3: Checking ID matching"

awk '
NR==FNR {
    pheno[$1" "$2]=$3
    next
}
{
    key=$1" "$2
    if (key in pheno) {
        matched++
        count[pheno[key]]++
    } else {
        missing++
    }
}
END {
    print "Matched IDs:", matched
    print "Missing IDs:", missing+0
    for (k in count) print "Phenotype", k, count[k]

    if (missing+0 > 0) {
        print "ERROR: Missing phenotype IDs."
        exit 1
    }
}
' "$PHENO_FILE" "${INPUT_BFILE}.fam"

echo ""
echo "Step 4: Creating phenotype-corrected PLINK dataset"

plink \
  --allow-no-sex \
  --bfile "$INPUT_BFILE" \
  --pheno "$PHENO_FILE" \
  --make-bed \
  --out "$PHENO_BFILE"

echo "Phenotype distribution after correction:"
awk '{print $6}' "${PHENO_BFILE}.fam" | sort | uniq -c

echo ""
echo "Step 5: Checking target SNP in BIM"

grep -w "$TARGET" "${PHENO_BFILE}.bim" || {
    echo "ERROR: $TARGET not found in ${PHENO_BFILE}.bim"
    exit 1
}

echo ""
echo "Step 6: Checking covariate file"

if [ ! -s "$COVAR" ]; then
    echo "ERROR: covariate file not found: $COVAR"
    exit 1
fi

echo "Using covariate file:"
ls -lh "$COVAR"

echo ""
echo "Step 7: Running logistic association adjusted for PC1-PC3"

plink \
  --allow-no-sex \
  --bfile "$PHENO_BFILE" \
  --covar "$COVAR" \
  --covar-name PC1,PC2,PC3 \
  --logistic hide-covar \
  --ci 0.95 \
  --adjust \
  --mind 0.05 \
  --geno 0.05 \
  --maf 0.01 \
  --hwe 1e-6 \
  --out "$ASSOC_OUT"

echo ""
echo "Step 8: Extracting $TARGET"

head -n 1 "${ASSOC_OUT}.assoc.logistic" > "$TARGET_RESULT"
grep -w "$TARGET" "${ASSOC_OUT}.assoc.logistic" >> "$TARGET_RESULT" || true

if [ "$(wc -l < "$TARGET_RESULT")" -lt 2 ]; then
    echo "ERROR: $TARGET not found in association output."
    cat "$TARGET_RESULT"
    exit 1
fi

echo ""
echo "Result with header:"
cat "$TARGET_RESULT"

echo ""
echo "Step 9: Extracting P value from ADD model"

awk -v target="$TARGET" '
NR==1 {
    for(i=1;i<=NF;i++) {
        if($i=="P") p=i
        if($i=="OR") or_col=i
        if($i=="STAT") stat_col=i
    }
}
index($2,target)>0 && $5=="ADD" {
    print "SNP:", $2
    print "CHR:", $1
    print "BP:", $3
    print "A1:", $4
    print "TEST:", $5
    if(or_col>0) print "OR:", $or_col
    if(stat_col>0) print "STAT:", $stat_col
    print "P value:", $p
}
' "${ASSOC_OUT}.assoc.logistic" > "$TARGET_SUMMARY"

echo ""
echo "Final summary:"
cat "$TARGET_SUMMARY"

echo ""
echo "Finished at $(date)"
BASH

chmod +x run_chr4_AFR0001_assoc_rs59892895_only.sh

nohup ./run_chr4_AFR0001_assoc_rs59892895_only.sh \
> logs_postassociation/nohup_chr4_AFR0001_assoc_rs59892895_only.log 2>&1 &

tail -f logs_postassociation/nohup_chr4_AFR0001_assoc_rs59892895_only.log
```

```bash
# Previous version (superseded; did not run correctly)

mkdir -p impute2_chr4 logs

nohup bash -c '
CHR=4
PART=1
CHR_START=1
CHR_END=31859046
CHUNK=1000000

for START in $(seq $CHR_START $CHUNK $CHR_END); do
    END=$((START + CHUNK - 1))

    if [ $END -gt $CHR_END ]; then
        END=$CHR_END
    fi

    echo "Running chr${CHR} part ${PART}: ${START}-${END} at $(date)"

    impute2 \
    -use_prephased_g \
    -m genetic_map_chr4_combined_b37.txt \
    -h 1000GP_Phase3_chr4.hap.gz \
    -l 1000GP_Phase3_chr4.legend.gz \
    -known_haps_g clean-GWA-data_chr4_nomiss.phased.haps \
    -int ${START} ${END} \
    -Ne 20000 \
    -o impute2_chr4/impute2_chr4_part${PART}_${START}_${END} \
    -phase \
    > logs/impute2_chr4_part${PART}_${START}_${END}.log 2>&1

    echo "Finished chr${CHR} part ${PART}: ${START}-${END} at $(date)"
done

echo "Finished chr4 imputation - part ${PART} at $(date)"
' > logs/nohup_impute2_chr4_part1.log 2>&1 &
```

### CHROMOSOME 1

### SHAPEIT

```bash
cd /mnt/projects/data/poag-br/new_analysis/new_chr1/chromosome_1

cat > run_chr1_shapeit_phasing.sh << 'EOF'
#!/bin/bash

BASE=/mnt/projects/data/poag-br/new_analysis/new_chr1/chromosome_1
REF=/mnt/projects/data/poag-br/new_analysis/1000GP_Phase3

PLINK=/mnt/projects/data/poag-br/new_analysis/clean-GWA-data_chr1
MAP=$REF/genetic_map_chr1_combined_b37.txt

OUTDIR=$BASE/phasing_chr1
LOGDIR=$OUTDIR/logs
OUT=$OUTDIR/clean-GWA-data_chr1.phased

THREADS=8

mkdir -p "$OUTDIR" "$LOGDIR"

echo "Starting SHAPEIT phasing for chr1 at $(date)"
echo "BASE: $BASE"
echo "PLINK prefix: $PLINK"
echo "MAP: $MAP"
echo "OUT: $OUT"

SHAPEIT=$(find /mnt/projects/data/poag-br/new_analysis/shapeit.v2.904.3.10.0-693.11.6.el7.x86_64 -type f -name "shapeit" 2>/dev/null | head -1)

if [ -z "$SHAPEIT" ]; then
    SHAPEIT=$(command -v shapeit)
fi

echo "SHAPEIT binary: $SHAPEIT"

if [ ! -f "${PLINK}.bed" ]; then
    echo "ERROR: missing ${PLINK}.bed"
    exit 1
fi

if [ ! -f "${PLINK}.bim" ]; then
    echo "ERROR: missing ${PLINK}.bim"
    exit 1
fi

if [ ! -f "${PLINK}.fam" ]; then
    echo "ERROR: missing ${PLINK}.fam"
    exit 1
fi

if [ ! -f "$MAP" ]; then
    echo "ERROR: missing map file: $MAP"
    exit 1
fi

if [ -z "$SHAPEIT" ] || [ ! -f "$SHAPEIT" ]; then
    echo "ERROR: SHAPEIT binary not found"
    exit 1
fi

chmod +x "$SHAPEIT" 2>/dev/null

echo "All input files found. Running SHAPEIT..."

"$SHAPEIT" \
    -B "$PLINK" \
    -M "$MAP" \
    -O "$OUT" \
    --thread "$THREADS" \
    > "$LOGDIR/shapeit_chr1.log" 2>&1

echo "SHAPEIT finished at $(date)"

echo "Checking output files:"
ls -lh "${OUT}.haps" "${OUT}.sample"

echo "Creating compatibility links in BASE folder..."
ln -sf "${OUT}.haps" "$BASE/clean-GWA-data_chr1_nomiss.phased.haps"
ln -sf "${OUT}.sample" "$BASE/clean-GWA-data_chr1_nomiss.phased.sample"

echo "Final files:"
ls -lh "$BASE/clean-GWA-data_chr1_nomiss.phased.haps" "$BASE/clean-GWA-data_chr1_nomiss.phased.sample"

echo "Done."
EOF

chmod +x run_chr1_shapeit_phasing.sh

nohup bash run_chr1_shapeit_phasing.sh > nohup_chr1_shapeit.log 2>&1 &

echo "PID:"
echo $!
```

### IMPUTATION
