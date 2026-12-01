#!/bin/bash
#SBATCH --job-name=ot_star_var
#SBATCH --partition=short
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=64
#SBATCH --time=00:59:00
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=lican.e.martinez@gmail.com
# star_var.sbatch  STAR re-mapping of ALL 72 Pespeni & Moczek 2021 RNAseq samples (PRJNA594858: NC, WA, IT)
# KEEPING the BAMs, for variant calling in transcripts (rnaseq_variants/). Same index, AGAT GTF and
# parameters as star_it_local_2026-10-19.sbatch (E. Zattara's NC/WA mapping), plus:
#   --twopassMode Basic (novel junctions), read group = sample alias, NH HI AS nM MD tags, BAM indexed.
# ReadsPerGene is kept too, to check concordance with the existing count matrix.
#   sbatch --array=0-2 star_var.sbatch      (runs.tsv split in 3 chunks; P samples at a time per node)
# Run from ~/ccad_jobs/ot_rnaseq_it (sra/ from dl_sra_all.sh, ref/ from star_it.sbatch MODE=index).

. /etc/profile
source ~/miniforge3/etc/profile.d/conda.sh; conda activate rnaseq
cd ~/ccad_jobs/ot_rnaseq_it
mkdir -p bam
P=${OT_PAR:-8}; T=$(( SLURM_CPUS_PER_TASK / P ))
K=${SLURM_ARRAY_TASK_COUNT:-1}; i=${SLURM_ARRAY_TASK_ID:-0}
one() {
  run=$1; alias=$2
  [ -s bam/${alias}.bam.bai ] && return
  W=/scratch/$SLURM_JOB_ID/$run; mkdir -p $W
  fasterq-dump --split-files -e $T -t $W -O $W sra/$run.sra
  if [ -s $W/${run}_1.fastq ] && [ -s $W/${run}_2.fastq ]; then set -- $W/${run}_1.fastq $W/${run}_2.fastq
  else set -- $(ls $W/${run}*.fastq | head -1); fi       # SRR10664677 (IT_AD4_M1): mate 1 empty, reads only in _2
  echo "$alias ($run): $*"
  STAR --runThreadN $T --genomeDir ref/STAR_index --readFilesIn "$@" \
       --sjdbGTFfile ref/Otau3.agat.gtf --twopassMode Basic --outFileNamePrefix $W/${alias}_ \
       --outSAMtype BAM SortedByCoordinate --outSAMattributes NH HI AS nM MD \
       --outSAMattrRGline ID:$alias SM:$alias PL:ILLUMINA --limitBAMsortRAM 10000000000 \
       --quantMode GeneCounts --outTmpDir $W/star_tmp
  mv $W/${alias}_Aligned.sortedByCoord.out.bam bam/${alias}.bam
  mv $W/${alias}_ReadsPerGene.out.tab $W/${alias}_Log.final.out bam/
  samtools index -@ $T bam/${alias}.bam
  rm -rf $W
}
export -f one; export T SLURM_JOB_ID
awk -v k=$K -v i=$i 'NR > 1 && (NR - 2) % k == i {print $1, $2}' runs.tsv | xargs -P $P -n 2 bash -c 'one "$@"' _
ls bam/*.bai | wc -l
