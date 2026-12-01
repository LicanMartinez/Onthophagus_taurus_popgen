#!/bin/bash
#SBATCH --job-name=ot_call_var
#SBATCH --partition=short
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=64
#SBATCH --time=00:59:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=lican.e.martinez@gmail.com
# call_var.sbatch  joint SNP calling in transcribed regions on the 72 STAR BAMs of star_var.sbatch, plus
# effect annotation (snpEff, custom DB from the AGAT annotation, which is GFF3; no UTR features in it).
#   Regions: every exon of Otau3.agat.gtf +- 1 kb (UTRs and the closest cis flank), merged, split into 64
#   chunks of similar total length; one bcftools mpileup | call per chunk, all at once (packs the node).
#   mpileup: -q 255 (STAR unique alignments only), -Q 20, AD/DP per sample, max depth 2000 per BAM;
#   call: multiallelic caller, variants only. Filters (QUAL, per-genotype DP, missingness) are applied in R.
# Outputs (in rnaseq_variants/): rnaseq_snps.vcf.gz (+ .csi), rnaseq_snps.ann.vcf.gz, rnaseq_snps.tsv.gz
#   (one row per biallelic SNP: CHROM POS REF ALT QUAL ANN, then GT:AD per sample), exons_1kb.bed
# Run from ~/ccad_jobs/ot_rnaseq_it:  sbatch call_var.sbatch

. /etc/profile
source ~/miniforge3/etc/profile.d/conda.sh; conda activate rnaseq
cd ~/ccad_jobs/ot_rnaseq_it
O=rnaseq_variants; W=/scratch/$SLURM_JOB_ID; C=$O/chunks; mkdir -p $O $C $W   # chunks in $HOME: a timed-out run resumes
N=$SLURM_CPUS_PER_TASK; REF=ref/Otau3.fasta
[ -s $REF.fai ] || samtools faidx $REF
ls bam/*.bam > $W/bams.txt; echo "BAMs: $(wc -l < $W/bams.txt)"
for b in $(cat $W/bams.txt); do [ -s $b.bai ] || { echo "no index: $b (re-run star_var)"; exit 1; }; done

# --- regions: exons +- 1 kb, merged, cut into N chunks of ~equal length ------------------------------
awk -F'\t' -v OFS='\t' 'NR == FNR {L[$1] = $2; next} $3 == "exon" {s = $4 - 1001; if (s < 0) s = 0;
  e = $5 + 1000; if (e > L[$1]) e = L[$1]; print $1, s, e}' $REF.fai ref/Otau3.agat.gtf |
  sort -k1,1 -k2,2n | awk -v OFS='\t' '$1 == c && $2 <= e {if ($3 > e) e = $3; next}
  {if (c != "") print c, s, e; c = $1; s = $2; e = $3} END {print c, s, e}' > $O/exons_1kb.bed
[ -s $C/c00.bed ] || awk -v n=$N -v OFS='\t' 'NR == FNR {tot += $3 - $2; next} {k = int(cum / (tot / n)); if (k >= n) k = n - 1;
  print > sprintf("'$C'/c%02d.bed", k); cum += $3 - $2}' $O/exons_1kb.bed $O/exons_1kb.bed
echo "regions: $(wc -l < $O/exons_1kb.bed), $(awk '{s += $3 - $2} END {print s}' $O/exons_1kb.bed) bp"

# --- calling, one chunk per core --------------------------------------------------------------------
call() { c=$1; [ -e ${c%.bed}.ok ] && return
  bcftools mpileup -Ou -f $REF -R $c -b $W/bams.txt -q 255 -Q 20 -d 2000 -a FORMAT/AD,FORMAT/DP 2> ${c%.bed}.mp.log |
    bcftools call -mv -Ob -o ${c%.bed}.bcf 2> ${c%.bed}.call.log && touch ${c%.bed}.ok && echo "done $c"; }
export -f call; export REF W C
ls $C/c*.bed | xargs -P $N -n 1 bash -c 'call "$@"' _
# a slow chunk can be split by hand into cNN_MM.bed (original kept as cNN.bed.split); every .bed needs its .ok
for c in $C/c*.bed; do [ -e ${c%.bed}.ok ] || { echo "chunks unfinished: resubmit"; exit 1; }; done
ls $C/c*.bcf | sort > $W/bcfs.txt
bcftools concat -f $W/bcfs.txt -Ou | bcftools sort -Ou -T $W/sort | bcftools norm -f $REF -m -any -Oz -o $O/rnaseq_snps.vcf.gz
bcftools index $O/rnaseq_snps.vcf.gz
bcftools stats $O/rnaseq_snps.vcf.gz > $O/rnaseq_snps.stats.txt

# --- effects: snpEff DB from the AGAT GTF (built once) ----------------------------------------------
S=ref/snpeff; G=Otau3
if [ ! -s $S/data/$G/snpEffectPredictor.bin ]; then
  mkdir -p $S/data/$G; cp ref/Otau3.agat.gtf $S/data/$G/genes.gff; ln -sf $(readlink -f $REF) $S/data/$G/sequences.fa   # AGAT output is GFF3 despite its name
  printf '%s.genome : Onthophagus taurus IU_Otau_3.0\n' $G > $S/snpEff.config
  snpEff -Xmx16g build -gff3 -noCheckCds -noCheckProtein -c $S/snpEff.config -dataDir $(readlink -f $S/data) $G > logs/snpeff_build.log 2>&1
fi
snpEff -Xmx16g ann -noStats -ud 1000 -c $S/snpEff.config -dataDir $(readlink -f $S/data) $G $O/rnaseq_snps.vcf.gz |
  bgzip -@ 8 > $O/rnaseq_snps.ann.vcf.gz

# --- flat table for R: biallelic SNPs, first ANN entry, GT:AD per sample -----------------------------
bcftools query -l $O/rnaseq_snps.vcf.gz | tr '\n' '\t' | sed 's/\t$/\n/' | sed 's/^/CHROM\tPOS\tREF\tALT\tQUAL\tANN\t/' > $W/hdr
bcftools view -v snps -m2 -M2 $O/rnaseq_snps.ann.vcf.gz |
  bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%QUAL\t%INFO/ANN[\t%GT:%AD]\n' |
  awk -F'\t' -v OFS='\t' '{split($6, a, ","); $6 = a[1]; print}' | cat $W/hdr - | gzip > $O/rnaseq_snps.tsv.gz
echo "biallelic SNPs: $(zcat $O/rnaseq_snps.tsv.gz | tail -n +2 | wc -l)"
cat $C/*.mp.log | grep -v '^\[mpileup\] maximum' | sort | uniq -c | head
rm -rf $W
