#!/bin/bash
# abc_estimparam_R41.slurm  STEP 2 for R4.1 -- parameter estimation.
#
# Differs from the generic abc_estimparam.slurm in one way that matters: it
# loops over SEVERAL scenarios, not one. That is forced by the result of step 1.
#
# WHY MORE THAN ONE SCENARIO. abcranger takes a single --chosenscen, but R4.1's
# model choice ended with the topology NOT identified: the modal scenario S2 has
# a class precision of 0.505, and the grouped `beachhead` forest moved East only
# +0.062 off a 1/3 prior with a healthy 0.310 OOB error (notes section 6.6.8).
# Conditioning every estimate on S2 alone would smuggle back in exactly the
# topology we just declared unidentifiable.
#
# What IS identified is that there was ONE arrival from Italy (nFromItaly,
# +0.141 over prior, recalls 0.908/0.852). So the scenarios below are the modal
# one plus one representative of each one-arrival beachhead group:
#
#   S2   West<-Italy, East<-Italy, Canberra<-West   modal (TWO arrivals)
#   S5   West<-Italy, East<-West, Canberra<-West    one arrival, West  is head
#   S10  East<-Italy, West<-East, Canberra<-West    one arrival, East  is head
#   S12  Canberra<-Italy, East<-Canberra, West<-East  one arrival, Canberra
#
# This is a SENSITIVITY CHECK, not a mosaic: one reference table, one design,
# one adequacy statement, read four ways. A parameter whose posterior is stable
# across the four is citable WITHOUT resolving the topology. One that moves is
# reported as conditional on the scenario, or not reported at all.
#
# WHICH PARAMETERS. Only the twelve every scenario declares identically:
# the five Ne, the three bottleneck time/size pairs, and tm. The EDGE TIMES
# (tiW, tiE, tiC, tWE, tWC, tEW, tEC, tCW, tCE) are deliberately excluded --
# they exist in different subsets of scenarios and mean different things in
# each, so "the entry date from Italy" is not one quantity across this set.
# Asking for a parameter a scenario does not declare returns blanks, not an
# error, which is how that mistake stays invisible.
#
# FLAG TRAP: in abcranger `-t` is TREES and `-j` is threads, the opposite of
# diyabc. Long forms only below.
#
#   sbatch abc_estimparam_R41.slurm
#   SCENS="2" PARAMS="Nd2" TAG=smoke sbatch abc_estimparam_R41.slurm

#SBATCH --job-name=ot_abc_estim_R41
# `mono`, not `short`: short caps at 1 h on Mulatona -- that cap is what turned
# the beachhead job (300043) into a TIMEOUT at 99.28% CPU efficiency.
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
DIR=${DIR:-$ROOT/out_ot_abc_R41/R4.1}
BIN=${BIN:-$ROOT/bin/abcranger}
NT=${SLURM_CPUS_PER_TASK:-32}

SCENS=${SCENS:-"2 5 10 12"}
PARAMS=${PARAMS:-"N1 N2 Nd2 Nd3 Nd4 Nb2 Nb3 Nb4 tb2 tb3 tb4 tm"}

# --noob is the out-of-bag sample behind NMAE/NMSE, which is how a parameter
# that was NOT identified announces itself: NMAE > 1 means relative error above
# 100%, i.e. the posterior is the prior with extra steps. Report that number
# next to every estimate; it is the gate on whether the estimate means anything.
NOOB=${NOOB:-2000}
NTREE=${NTREE:-1000}
TAG=${TAG:-}

cd "$DIR" || { echo "no such dir: $DIR" >&2; exit 1; }
OUT=${OUT:-$DIR/estim${TAG:+_$TAG}}
mkdir -p "$OUT"

echo "host=$(hostname) threads=$NT noob=$NOOB ntree=$NTREE"
echo "dir=$DIR"
echo "out=$OUT"
echo "reftable: $(stat -c%s reftable.bin) bytes, $(sed -n 2p reftable.log) records"
echo "scenarios: $SCENS"
echo "parameters: $PARAMS"

rc_all=0
for S in $SCENS; do
  for P in $PARAMS; do
    NAME="s${S}_${P}"
    echo "=============================================================="
    echo "scenario $S  parameter $P  ($(date +%H:%M:%S))"
    t0=$(date +%s)
    "$BIN" --header headerRF.txt --reftable reftable.bin \
           --statobs statobs_fixed.txt \
           --output "$OUT/estim_${NAME}" --parameter "$P" \
           --chosenscen "$S" --noob "$NOOB" \
           --ntree "$NTREE" --threads "$NT" --noisecolumns 5 \
        > "$OUT/estim_${NAME}.log" 2>&1
    rc=$?
    echo "  exit=$rc  wall=$(( $(date +%s) - t0 ))s"
    if [ "$rc" -ne 0 ]; then
        rc_all=1
        echo "  --- tail of log ---"; tail -20 "$OUT/estim_${NAME}.log"
    else
        sed -n '1,2p' "$OUT/estim_${NAME}.predictions" 2>/dev/null | sed 's/^/  /'
        grep -iE 'NMAE|NMSE' "$OUT/estim_${NAME}.oobstats" 2>/dev/null | sed 's/^/  /'
    fi
  done
done

echo "=============================================================="
echo "done ($(date +%H:%M:%S)). rc_all=$rc_all"
exit "$rc_all"
