# RNA/cDNA amplicon batch (20260809) supporting Figure 2I
# Adapted from run-8-25.sh using the same alignment and A-to-I editing pipeline.
# The 20260809 batch contains 60 FASTQ files; 27 of them (9 RBPs x 3 conditions)
# were selected for Figure 2I and deposited in NCBI SRA (see ../FGS/accession_map.tsv).

# 1. Enter the batch directory and unpack
cd /public/home/Songlab/yajq/work/2026/20260213-Apobec_C22/20260626FGS/FGS/RAW-data/20260809
unzip SD260809101317_rawdata.zip

# 2. Set tool and reference paths
export SAMTOOLS="/public/home/Songlab/xial/miniconda3/envs/Nanopore/bin/samtools"
export MINIMAP2="/public/home/Songlab/xial/miniconda3/envs/Nanopore/bin/minimap2"
export REF="/public/home/Songlab/yajq/work/2026/20260213-Apobec_C22/20260626FGS/FGS/RAW-data/20260708/reference/target_ref.fa"

# 3. Create output directories
mkdir -p bam results_AI_qual30_cov30

# 4. Align each FASTQ with Minimap2 and sort/index BAM
find . -name "*.fastq.gz" -type f | while read fq; do
    base=$(basename "$fq" .fastq.gz)
    echo "Processing $base"
    $MINIMAP2 -ax map-ont ${REF}.mmi "$fq" > bam/${base}.sam 2> bam/${base}.align.log
    $SAMTOOLS sort -o bam/${base}.bam bam/${base}.sam
    $SAMTOOLS index bam/${base}.bam
    rm bam/${base}.sam
done

# 5. Call A-to-I editing sites (minimum coverage depth 30, minimum base quality 30)
perl /public/home/Songlab/yajq/work/2026/20260213-Apobec_C22/20260626FGS/FGS/RAW-data/20260708/results_AI_qual30_cov30-new/editing_site_call_from_RNAseq_ADAR_20170512.pl --in ./bam --out ./results_AI_qual30_cov30

# 6. Symlink per-sample level files into a single directory for plotting
cd results_AI_qual30_cov30
mkdir -p all_txt
for d in */; do
    sample=$(basename "$d")
    ln -sf "$(pwd)/$d/${sample}.all.levels.txt" "all_txt/${sample}.all.levels.txt"
done
cd ..

echo "All samples processed. Results: results_AI_qual30_cov30/all_txt/"
