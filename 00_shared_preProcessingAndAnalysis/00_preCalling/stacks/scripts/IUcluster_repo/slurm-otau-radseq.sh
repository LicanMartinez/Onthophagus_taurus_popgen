#!/bin/bash
#####  Constructed by HPC everywhere #####
#SBATCH -A general
#SBATCH --mail-user=ezattara@comahue-conicet.gob.ar
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=8
#SBATCH --time=3-12:0:00
#SBATCH --mem=32gb
#SBATCH --mail-type=FAIL,BEGIN,END
#SBATCH --job-name=otau_radseq

######  Module commands #####
module load samtools/1.10
module load bwa/0.7.12

###### Variables

WORKDIR=/N/u/ezattara/Carbonate/slate/otau_radseq
NCORES=8
SAMPLEDATA=/N/u/ezattara/Carbonate/slate/otau_radseq/CGRADSS220809-01/allsamples
GENOME=/N/u/ezattara/Carbonate/slate/otau_radseq/Otau3.fasta
BWALIGNMENTS=BWA_alignments
STACKSOUT=stacks
SAMPLEMAP=allpops.tsv
POPOUT=populations

######  Job commands go below this line #####

## STEP 1 - INDEX REFERENCE GENOME - DONE
#cd $WORKDIR
#bwa index $GENOME # index reference genome

## STEP2 - MAP DATA TO REFERENCE GENOME

cd $WORKDIR
mkdir $BWALIGNMENTS

cd $SAMPLEDATA

for i in $(ls -1 *_1.fq.gz | sed 's/\_1.fq.gz//')
  do bwa mem \
    -t $NCORES \
    $GENOME \
    $i\_1.fq.gz \
    $i\_2.fq.gz | samtools view -b > $WORKDIR/$BWALIGNMENTS/$i\_algn.bam
done

## STEP3 -  

#sort and index bam files
cd $WORKDIR/$BWALIGNMENTS
for i in $(ls -1 *_algn.bam | sed 's/_algn.bam//')
  do
    samtools sort $i\_algn.bam > $i\_sorted_algn.bam
    samtools index $i\_sorted_algn.bam
done

# move sorted bams to new folder
mkdir sorted
mv *sorted* ./sorted

## STEP4 -  VARIANT CALLING

cd $WORKDIR
mkdir $STACKSOUT

# variant calling
/N/u/ezattara/Carbonate/bin/stacks-2.64/gstacks \
  -I $WORKDIR/$BWALIGNMENTS/sorted \
  -O $STACKSOUT \
  -M $SAMPLEMAP \
  -t $NCORES

## STEP5 -  POPULATION ANALYSIS

cd $WORKDIR/$STACKSOUT
mkdir $POPOUT

cd $WORKDIR

/N/u/ezattara/Carbonate/bin/stacks-2.64/populations \
  -P $STACKSOUT \
  -O $STACKSOUT/$POPOUT \
  -M $SAMPLEMAP \
  --min-mac 2 \
  -t 8 \
  --hwe \
  --smooth \
  --bootstrap-archive \
  --bootstrap
