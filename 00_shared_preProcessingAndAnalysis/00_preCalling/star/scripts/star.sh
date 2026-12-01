#!/usr/bin/env bash
# star.sh  RNAseq alignment + gene-level counts (external, ALREADY RUN)
# -----------------------------------------------------------------------------
# The RNAseq counts consumed by 05_selection/transcriptomics/zz_legacy/scripts/rnaseq_de.R come from Pespeni &
# Moczek (2021) reads (different individuals/populations than the RADseq data:
# W. Australia, N. Carolina, one European site; stages L3L/PP1/PD1/AD4; both
# sexes) aligned with STAR to IU_Otau_3.0 and summarised to per-gene counts.
# The resulting matrix is 00_shared_preProcessingAndAnalysis/01_data/rnaseq_STAR_counts/all_samples_gene_counts_strR.tsv.
#
# This step ran on the cluster and is NOT reproduced here; it is documented for
# methods/reproducibility. Outline:
#   STAR --runMode genomeGenerate  --genomeDir <idx> --genomeFastaFiles <ref> --sjdbGTFfile Otau3.gtf
#   STAR --genomeDir <idx> --readFilesIn <R1> <R2> --quantMode GeneCounts ...   # per sample
#   # column 'strR' (reverse-stranded counts) collated across samples ->
#   #   00_shared_preProcessingAndAnalysis/01_data/rnaseq_STAR_counts/all_samples_gene_counts_strR.tsv
