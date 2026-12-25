# 1. 进入数据目录并解压
cd /public/home/Songlab/yajq/work/2026/20260213-Apobec_C22/20260626FGS/FGS/RAW-data/20260825
unzip SD260825094340_rawdata.zip

# 2. 设置环境变量
export SAMTOOLS="/public/home/Songlab/xial/miniconda3/envs/Nanopore/bin/samtools"
export MINIMAP2="/public/home/Songlab/xial/miniconda3/envs/Nanopore/bin/minimap2"
export REF="/public/home/Songlab/yajq/work/2026/20260213-Apobec_C22/20260626FGS/FGS/RAW-data/20260708/reference/target_ref.fa"

# 3. 创建目录
mkdir -p bam results_AI_qual30_cov30

# 4. 查找所有 fastq.gz 文件（可能在当前目录或子目录）
find . -name "*.fastq.gz" -type f | while read fq; do
    # 获取基本名称（去掉路径和扩展名）
    base=$(basename "$fq" .fastq.gz)
    echo "Processing $base"
    # 比对
    $MINIMAP2 -ax map-ont ${REF}.mmi "$fq" > bam/${base}.sam 2> bam/${base}.align.log
    # 排序转BAM
    $SAMTOOLS sort -o bam/${base}.bam bam/${base}.sam
    $SAMTOOLS index bam/${base}.bam
    rm bam/${base}.sam
done

# 5. 运行编辑位点检测脚本
perl /public/home/Songlab/yajq/work/2026/20260213-Apobec_C22/20260626FGS/FGS/RAW-data/20260708/results_AI_qual30_cov30-new/editing_site_call_from_RNAseq_ADAR_20170512.pl --in ./bam --out ./results_AI_qual30_cov30

# 6. 将结果软链接到统一目录（方便查看）
cd results_AI_qual30_cov30
mkdir -p all_txt
for d in */; do
    sample=$(basename "$d")
    ln -sf "$(pwd)/$d/${sample}.all.levels.txt" "all_txt/${sample}.all.levels.txt"
done
cd ..

echo "所有样本处理完成！结果位于 results_AI_qual30_cov30/all_txt/"
