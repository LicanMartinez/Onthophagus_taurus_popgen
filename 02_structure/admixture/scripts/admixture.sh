#!/usr/bin/env bash
# admixture.sh  ADMIXTURE ancestry inference (external, ALREADY RUN)
# -----------------------------------------------------------------------------
# Documents how the admixture.{K}.Q / loglikelihood_table.csv files consumed by
# 02_structure/admixture/scripts/admixture.R were produced. Run per Stacks set; outputs in 02_structure/admixture/files/<set>/ (reorg v2)
# (the paper uses maf05_R95 for reporting; per-K Q read from mac1_R95  see the
# note in config.R). Requires plink + admixture on PATH.
set -euo pipefail

POP=00_shared_preProcessingAndAnalysis/02_populations/populations_maf5_R95_all192   # (repeat in mac1_R95 as needed)
mkdir -p 02_structure/admixture/files/maf5_R95_all192
cd 02_structure/admixture/files/maf5_R95_all192

# plink: recode Stacks .plink into 12-coded ped for ADMIXTURE
plink --file "../../../../${POP}/populations.plink" --recode12 --out admixture --allow-extra-chr

# ADMIXTURE for K = 1..9 with cross-validation
for K in 1 2 3 4 5 6 7 8 9; do
  admixture32 --cv admixture.ped $K -j6 | tee log${K}.out
done

# collect log-likelihoods into a CSV
csv_file="loglikelihood_table.csv"
echo "k,logLik" > "$csv_file"
for i in {1..9}; do
  file="log${i}.out"
  if [ -e "$file" ]; then
    loglikelihood=$(grep "^Loglikelihood:" "$file" | awk '{print $2}')
    echo "${file:3:1},$loglikelihood" >> "$csv_file"
  fi
done
