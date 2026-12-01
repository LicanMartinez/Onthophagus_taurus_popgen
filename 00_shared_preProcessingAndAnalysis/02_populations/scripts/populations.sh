#!/usr/bin/env bash
# populations.sh  Stacks `populations` variant calling (external, ALREADY RUN)
# -----------------------------------------------------------------------------
# Reference script documenting how the populations_output/* SNP sets were built
# from the 00_shared_preProcessingAndAnalysis/00_preCalling/stacks/files/gstacks catalog. Outputs are already on disk; the R pipeline reads
# them via 00_shared_preProcessingAndAnalysis/03_furtherProcessing/scripts/import_snps.R (and 02/06). Run in WSL/Linux with Stacks
# v2.64 on PATH, from .../Onthophagus (repo root).
set -euo pipefail

# Neutral dataset (maf >= 5%, R >= 95%): PCA, ADMIXTURE, RADpainter
mkdir -p 00_shared_preProcessingAndAnalysis/02_populations/populations_maf5_R95_all192
populations -P ./00_shared_preProcessingAndAnalysis/00_preCalling/stacks/files/gstacks/ -O 00_shared_preProcessingAndAnalysis/02_populations/populations_maf5_R95_all192 \
  -M ./00_shared_preProcessingAndAnalysis/01_data/popmaps/popmap_continents.txt \
  --min-maf 0.05 -R 0.95 -t 4 --vcf --radpainter --plink

# Selection dataset (maf >= 1%, R >= 95%): Fst / PBS scans, summary stats
mkdir -p 00_shared_preProcessingAndAnalysis/02_populations/populations_maf1_R95_all192
populations -P ./00_shared_preProcessingAndAnalysis/00_preCalling/stacks/files/gstacks/ -O 00_shared_preProcessingAndAnalysis/02_populations/populations_maf1_R95_all192 \
  -M ./00_shared_preProcessingAndAnalysis/01_data/popmaps/popmap_continents.txt \
  --min-maf 0.01 -R 0.95 -t 4 --vcf --radpainter --plink

# Intra-continental North America (mac >= 1, R >= 95%)
mkdir -p 00_shared_preProcessingAndAnalysis/02_populations/populations_mac1_R95_usa103
populations -P ./00_shared_preProcessingAndAnalysis/00_preCalling/stacks/files/gstacks/ -O 00_shared_preProcessingAndAnalysis/02_populations/populations_mac1_R95_usa103 \
  -M ./00_shared_preProcessingAndAnalysis/01_data/popmaps/popmap_usa.txt \
  --min-mac 1 -R 0.95 -t 4 --vcf

# Intra-continental Australia (mac >= 1, R >= 95%)
mkdir -p 00_shared_preProcessingAndAnalysis/02_populations/populations_mac1_R95_aus38
populations -P ./00_shared_preProcessingAndAnalysis/00_preCalling/stacks/files/gstacks/ -O 00_shared_preProcessingAndAnalysis/02_populations/populations_mac1_R95_aus38 \
  -M ./00_shared_preProcessingAndAnalysis/01_data/popmaps/popmap_Australia.txt \
  --min-mac 1 -R 0.95 -t 4 --vcf
