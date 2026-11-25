# FALCON_influenza_analysis_ONT
Analysis of ONT data from falcons

# data location
/home/sudhir/ONT_viral_Assembly/SUDHIR_FALCON

##


conda activate dorado

FALCON_influenza_analysis_ONT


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

# Full run (SUP model, trimming disabled so demux can use the full read)
dorado basecaller sup POD5s/ --device cuda:all --no-trim --models-directory dorado_models > basecalling/all_reads_sup_no_trim.bam 2> basecalling/full_sup_no_trim.log
