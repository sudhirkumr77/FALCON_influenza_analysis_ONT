# FALCON_influenza_analysis_ONT
Analysis of ONT data from falcons

# data location
/home/sudhir/ONT_viral_Assembly/SUDHIR_FALCON


conda activate dorado


##01 Download basecalling models (run from the working directory with POD5s/)
dorado download --model fast --data POD5s/
dorado download --model hac --data POD5s/
dorado download --model sup --data POD5s/


# 02. Move models into a folder (adjust the pattern to the downloaded model names)
mkdir -p dorado_models
mv dna_r10.4.1_e8.2_400bps_* dorado_models/

# 02. Run basecalling
# Optional pilot run on 1000 reads
mkdir -p basecalling

# 03 Full run (SUP model, trimming disabled so demux can use the full read)
dorado basecaller sup POD5s/ --device cuda:all --no-trim --models-directory dorado_models > basecalling/all_reads_sup_no_trim.bam 2> basecalling/full_sup_no_trim.log

# 04 Demultiplex
dorado demux --kit-name SQK-NBD114-24 --barcode-both-ends --output-dir demux_nbd24 --emit-summary --emit-fastq basecalling/all_reads_sup_no_trim.bam 2> demux_nbd24.log
# check with single barcode if stats improve
dorado demux \
    --kit-name SQK-NBD114-24 \
    --output-dir demux_nbd24_single_barcode \
    --emit-summary \
    --emit-fastq \
    basecalling/all_reads_sup_no_trim.bam 2> demux_nbd24_single_barcode.log
    
### CHECK FASTQ STATS HERE 
seqkit stats -T demux_nbd24/Falcon_AIV/213BN/20260124_1452_0_FBF05829_25688c03/fastq_pass/barcode01/FBF05829_pass_barcode01_25688c03_00000000_0.fastq > 01_raw_stats_demux.txt

cp demux_nbd24/Falcon_AIV/213BN/20260124_1452_0_FBF05829_25688c03/fastq_pass/barcode01/FBF05829_pass_barcode01_25688c03_00000000_0.fastq FALCON_AIV.fastq
#############################################
# 8. Filter reads (Q>=14, length>=200) and run NanoPlot QC

conda activate base

mkdir -p filtered logs

for f in \
    FALCON_AIV.fastq
do
    sample="${f%.fastq}"
    echo "Processing: $sample"

    NanoFilt \
        -q 14 \
        -l 200 \
        --logfile "logs/${sample}_nanofilt.log" \
        "$f" \
        > "filtered/${sample}.q14_len200.fastq" \
        || { echo "NanoFilt failed for $sample"; continue; }

    NanoPlot \
        --fastq "filtered/${sample}.q14_len200.fastq" \
        --outdir "Out_${sample}.q14_len200" \
        --threads 8 \
        || echo "NanoPlot failed for $sample"

    echo "Finished: $sample"
done

mkdir -p NanoPlot_stats

for i in Out_*q14_len200/; do
    sample="${i#Out_}"
    sample="${sample%/}"
    cp "$i/NanoStats.txt" "NanoPlot_stats/NanoStats_${sample}.txt"
done

### python merge_2_cols.py -p "NanoStats_*.txt" -o merged_NanoStats.tsv


## assemble with IRMA


INPUT_DIR="/home/sudhir/ONT_viral_Assembly/SUDHIR_FALCON/filtered"


OUTPUT_DIR="/home/sudhir/ONT_viral_Assembly/SUDHIR_FALCON/assembly"

conda activate /home/sudhir/miniconda3/envs/irma

mkdir -p "$OUTPUT_DIR"

for f in "$INPUT_DIR"/*.q14_len200.fastq; do
    sample=$(basename "$f" .q14_len200.fastq)
    IRMA FLU-minion "$f" "$OUTPUT_DIR/${sample}_IRMA_MINION"
done

for f in "$INPUT_DIR"/*.q14_len200.fastq; do
    sample=$(basename "$f" .q14_len200.fastq)
    IRMA FLU-minion "$f" "$OUTPUT_DIR/${sample}_IRMA"
done
