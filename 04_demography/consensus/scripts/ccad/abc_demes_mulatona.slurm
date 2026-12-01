#!/bin/bash
# abc_demes_mulatona.slurm  ABC scenario 4 (R3 priors) with ONE Australian deme in place of Australia (PLAN D19).
#
# Same dump as abc_s4_bigdump.slurm (abc_lda_dump.sh --stage R3 --only 4), but the .snp keeps only the
# deme's individuals in population 4 (snp_<deme>/R3.snp) and the design's R3 n_loci is the deme file's
# count after DIYABC's MAF 0.01 filter (design_<deme>.json: East 8818, West+Canberra 8884).
# Timing (smoke on Mulatona short, 32 threads): 500 records in 11 min -> 25k records ~9 h.
# Remote dir ~/ccad_jobs/ot_abc_demes/ (bin -> ../ot_abc/bin, abc_lda_dump.sh, abc_build.py, snp_*/, design_*.json)
#   sbatch --export=ALL,DEME=Australia_East abc_demes_mulatona.slurm
# Output: S4_<deme>/{refstats_S4.txt, statobs_S4.txt}  ->  local 04_demography/consensus/files/abc_demes/

#SBATCH --job-name=ot_abc_deme
#SBATCH --partition=mono
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --time=0-15:00:00
#SBATCH --output=%x_%j.out
#SBATCH --error=%x_%j.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=lican.e.martinez@gmail.com

. /etc/profile
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"

DEME=${DEME:?set DEME}; NPER=${NPER:-5000}; NBATCH=${NBATCH:-5}
date
DESIGN=design_$DEME.json bash ./abc_lda_dump.sh --stage R3 --winner R1=4 --winner R2=1 --only 4 \
     --src snp_$DEME --out S4_$DEME --nper "$NPER" --nbatch "$NBATCH" --threads "$SLURM_CPUS_PER_TASK"
date
