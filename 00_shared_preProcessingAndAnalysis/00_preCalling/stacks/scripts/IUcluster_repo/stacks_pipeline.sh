
# required dependencies:
  # bwa (mapping)
  # samtools (data manipulation)
  # stacks (variant calling and popgen summaries)
  # seqtk (subsampling)


mkdir samples_subset

# subsample reads
cd samples # direcvtory with the raw reads as paired fq.gz files

for i in $(ls -1 *_1.fq.gz | sed 's/\_1.fq.gz//')
  do 
    seqtk sample -s100 $i\_1.fq.gz 10000 > ../samples_subset/$i\_1.fq.gz
    seqtk sample -s100 $i\_2.fq.gz 10000 > ../samples_subset/$i\_2.fq.gz
done

cd ../


# map reads to reference genome

bwa index Otaur.scaffolds.fa # index reference genome

mkdir BWA_alignments_subset.data # carpeta donde van a ir los alignments del pipeline version subseteada
mkdir BWA_alignments # same for full data


cd ./samples_subset # carpeta con las secuencias a analizar, replace 'samples_subset' by ´samples´ for full data

for i in $(ls -1 *_1.fq.gz | sed 's/\_1.fq.gz//')
  do bwa mem \
    -t 8 \
    ../Otaur.scaffolds.fa \
    $i\_1.fq.gz \
    $i\_2.fq.gz | samtools view -b > ../BWA_alignments_subset.data/$i\_algn.bam # delete '_subset.data' from paths hereafter to use full data instead of subsampled
done

cd ../

# sort and index bam files
for i in $(ls -1 BWA_alignments_subset.data/*_algn.bam | sed 's/_algn.bam//')
  do

    samtools sort $i\_algn.bam > $i\_sorted_algn.bam

    samtools index $i\_sorted_algn.bam

done

# move sorted bams to new folder
mkdir BWA_alignments_subset.data/sorted
mv BWA_alignments/*sorted* BWA_alignments_subset.data/sorted

# variant calling
mkdir stacks

# ref_map.pl wraper, put aside for now to control stages of pipeline more in detail

# mkdir stacks/ref_map_output
# 
# ref_map.pl \
#   -T 8 \
#   --samples ./BWA_alignments_/sorted \
#   --popmap ./stacks/popmap2.txt \
#   -o stacks/ref_map_output_pm2 \
#   -X "populations: --fstats" \  # computes pairwise Fsts
#   -X "populations: --min-mac" \  # minimum 2 copies of an allele in the metapop
#   -X "populations: --hwe" \  # computes divergence from HW equilibrium
#   -X "populations: --smooth" \  # enable kernel-smoothed Pi, Fis, Fst, Fst', and Phi_st calculations
#   -X "populations: --bootstrap-archive" \
#   -X "populations: --bootstrap"


mkdir stacks/gstacks_pm2

# variant calling
gstacks \
  -I ./BWA_alignments_subset.data/sorted \
  -O ./stacks/gstacks_pm2 \
  -M ./popmap2.txt \
  -t 8


# pop analysis

mkdir stacks/populations_pm2

populations \
  -P ./stacks/gstacks_pm2 \
  -O ./stacks/populations_pm2 \
  -M ./popmap2.txt \
  --min-mac 2 \
  -t 8 \
  --hwe \
  --smooth \
  --bootstrap-archive \
  --bootstrap
  
  

