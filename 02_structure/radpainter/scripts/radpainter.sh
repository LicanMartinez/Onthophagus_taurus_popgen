#!/usr/bin/env bash
# radpainter.sh  fineRADstructure coancestry + MCMC tree (external, ALREADY RUN)
# -----------------------------------------------------------------------------
# Documents how the coancestry / MCMC / tree files consumed by
# 02_structure/radpainter/scripts/radpainter.R were produced from the maf05_R95 haplotype radpainter
# input. Requires the compiled binaries in resources/fineRADstructure/.
set -euo pipefail

# Outputs live in 02_structure/radpainter/files/<dataset>/ (reorg v2): RADpainter writes the
# chunk files next to its input in the Stacks run, so they are moved out right after.
OUTD=./02_structure/radpainter/files/maf5_R95_all192
mkdir -p "$OUTD"

# 1) coancestry (chunk counts)
./resources/fineRADstructure/RADpainter paint \
  ./00_shared_preProcessingAndAnalysis/02_populations/populations_maf5_R95_all192/populations.haps.radpainter
mv ./00_shared_preProcessingAndAnalysis/02_populations/populations_maf5_R95_all192/populations.haps_{chunks,missingness,missingnessMatrix}.out "$OUTD/"

# 2) MCMC clustering
./resources/fineRADstructure/finestructure -X -Y \
  ./02_structure/radpainter/files/maf5_R95_all192/populations.haps_chunks.out \
  ./02_structure/radpainter/files/maf5_R95_all192/populations.haps_chunks.mcmc.xml

# 3) tree building
./resources/fineRADstructure/finestructure -m T -X -Y \
  ./02_structure/radpainter/files/maf5_R95_all192/populations.haps_chunks.out \
  ./02_structure/radpainter/files/maf5_R95_all192/populations.haps_chunks.mcmc.xml \
  ./02_structure/radpainter/files/maf5_R95_all192/populations.haps_chunks.mcmcTree.xml
