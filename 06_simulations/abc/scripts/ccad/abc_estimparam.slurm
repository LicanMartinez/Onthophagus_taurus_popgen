#!/bin/bash
# abc_estimparam.slurm  STEP 2 of the canonical per-round ABC pipeline.
# Revision item G2.3. See admin_docs/notes_wp3_abc_state.md section 6.1.
#
# The three steps of a round, in order:
#   1. model choice     abc_ccad_R2.slurm (or the chain driver)
#   2. PARAMETER ESTIMATION -- this script
#   3. posterior check  abc_postcheck.slurm
#
# NO NEW SIMULATION HAPPENS HERE. abcranger re-reads the reference table that
# step 1 already built and grows a regression forest per parameter, so a round
# that cost 7 h of simulation costs minutes to estimate. This is why the model
# choice job keeps reftable.bin instead of deleting it with the other *.bin.
#
# abcranger takes ONE --parameter per invocation, hence the loop. Only
# parameters the CHOSEN scenario actually declares can be estimated: asking for
# one it does not use gives a column of blanks, not an error.
#
# FLAG TRAP, paid for once already: in abcranger `-t` is the number of TREES
# and `-j` is the thread count -- the exact opposite of diyabc, where `-t` is
# threads. Long forms only below (--ntree / --threads), so the two tools cannot
# be confused by pattern-matching a letter.
#
# Submit from ~/ccad_jobs/ot_abc on Mulatona, overriding as needed:
#   sbatch abc_estimparam.slurm
#   STAGE=R3 SCEN=2 PARAMS="tiU NbU ru" sbatch abc_estimparam.slurm

#SBATCH --job-name=ot_abc_estim
# `mono`, not `short`: short caps at 1 h and R2's table is 150k x 118, three
# times R1's, over ten parameters instead of six. `mono` is mononode, not
# monocore (MaxNodes=1, MaxCPUsPerNode=UNLIMITED), ceiling 2 days.
#SBATCH --partition=mono
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --time=0-03:00:00
#SBATCH --output=%x_%j.out
#SBATCH --error=%x_%j.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=lican.e.martinez@gmail.com

. /etc/profile
set -u

ROOT=${ROOT:-$HOME/ccad_jobs/ot_abc}
STAGE=${STAGE:-R2}
# Where step 1 left the reference table. The model-choice job writes to
# out_<job-name>/<stage>/, so this default tracks abc_ccad_R2.slurm.
DIR=${DIR:-$ROOT/out_ot_abc_R2/$STAGE}
BIN=${BIN:-$ROOT/bin/abcranger}
NT=${SLURM_CPUS_PER_TASK:-32}

# The winning scenario, and the parameters IT declares -- not every parameter
# in the header. R2 scenario 1 is "Australia founded from Italy alone", which
# uses no admixture rate for the invasion: ra and rb belong to scenarios 4/5/6
# and asking for them here would return blanks.
SCEN=${SCEN:-1}
PARAMS=${PARAMS:-"ti Nb tb N4 rs tm1 tm2 N1 N2 N3"}

# --noob is the out-of-bag sample used to report NMAE/NMSE, which is how a
# parameter that was NOT identified announces itself: NMAE > 1 means relative
# error above 100%, i.e. the posterior is the prior with extra steps. That
# number decides which priors may be narrowed for step 3 -- narrowing an
# unidentified one imposes a constraint the data never supported and makes the
# adequacy check WORSE (R1 variant A: 8.0% against variant B's 2.0%).
NOOB=${NOOB:-2000}
NTREE=${NTREE:-1000}

cd "$DIR" || { echo "no such dir: $DIR" >&2; exit 1; }
echo "host=$(hostname) threads=$NT stage=$STAGE scen=$SCEN noob=$NOOB ntree=$NTREE"
echo "dir=$DIR"
echo "reftable: $(stat -c%s reftable.bin) bytes, $(sed -n 2p reftable.log) records"
echo "parameters: $PARAMS"

rc_all=0
for P in $PARAMS; do
    echo "=============================================================="
    echo "parameter $P  ($(date +%H:%M:%S))"
    "$BIN" --header headerRF.txt --reftable reftable.bin \
           --statobs statobs_fixed.txt \
           --output "estim_${P}" --parameter "$P" \
           --chosenscen "$SCEN" --noob "$NOOB" \
           --ntree "$NTREE" --threads "$NT" --noisecolumns 5 \
        > "estim_${P}.log" 2>&1
    rc=$?
    echo "  exit=$rc"
    if [ "$rc" -ne 0 ]; then
        rc_all=1
        echo "  --- tail of log ---"; tail -20 "estim_${P}.log"
    else
        # The point estimate and the interval that step 3 will use as priors.
        sed -n '1,2p' "estim_${P}.predictions" 2>/dev/null | sed 's/^/  /'
        grep -iE 'NMAE|NMSE' "estim_${P}.oobstats" 2>/dev/null | sed 's/^/  /'
    fi
done

echo "=============================================================="
echo "done ($(date +%H:%M:%S)). rc_all=$rc_all"
exit "$rc_all"
