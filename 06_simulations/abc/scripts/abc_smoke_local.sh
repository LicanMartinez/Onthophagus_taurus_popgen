#!/bin/bash
# abc_smoke_local.sh  local smoke test of the ABC chain, before any of it
# costs cluster time. Revision item G2.3, see admin_docs/PLAN.md WP3.
#
# Run under WSL, from anywhere:
#   bash 06_simulations/abc/scripts/abc_smoke_local.sh          # everything
#   LANES=unit bash .../abc_smoke_local.sh            # just the unit test
#   LANES="unit a" bash .../abc_smoke_local.sh        # skip the slow lane
#
# THREE LANES, BECAUSE ONE LANE CANNOT TEST BOTH THINGS AT ONCE. The previous
# version tried to prove the chain is correct AND that the watchdog behaves, in
# a single pass, by setting the watchdog budget deliberately short. That made
# every stage a watchdog test and no stage a clean correctness test -- and it
# is how R3 came to be recorded as "failed" when it was healthy and merely
# slow. The two questions are now asked separately.
#
#   unit  run_watchdogged against a fake simulator. Seconds, no DIYABC, no WSL.
#         Delegated to abc_watchdog_test.sh.
#   A     CORRECTNESS, with a budget generous enough that the watchdog never
#         enters the picture. Tiny reference tables, all five stages:
#           1. no malformed scenario. DIYABC does not error on one; it writes a
#              44-byte reference table and carries on.
#           2. the chain still runs with R1b removed.
#           3. the new Nd*/LU priors resolve and DIYABC accepts them.
#           4. NREF_PER_SC picks a different table size per stage.
#           5. abcranger copes with an 8-scenario round -- never once tested,
#              because R4a/R4w/R4e/R4c has never reached that step.
#   B     the watchdog against the REAL binary: no false fire on a healthy run,
#         a fire on a genuinely wedged one (SIGSTOP stands in for the hang),
#         and resume topping the table back up afterwards.
set -euo pipefail

SRC="${SRC:-/mnt/d/Lican/uni/Doctorado/Workspace/Onthophagus}"
T="${T:-/home/lican/abc_smoke_v2}"
BIN="${BIN:-/home/lican/abc_smoke/bin}"
[ -x "$BIN/diyabc" ] || BIN=/home/lican/abc_smoke
LANES="${LANES:-unit a b}"

has_lane() { case " $LANES " in *" $1 "*) return 0;; *) return 1;; esac; }
hdr() { echo; echo "================= $* ================="; }

# --------------------------------------------------------------- lane: unit
if has_lane unit; then
    hdr "LANE unit -- run_watchdogged vs a fake simulator"
    bash "$SRC/06_simulations/abc/scripts/abc_watchdog_test.sh"
fi

# ------------------------------------------------------------------ staging
# KEEP=1 reuses whatever is already in $T instead of wiping it. The driver
# resumes a half-built reference table, so after an interruption -- a WSL crash
# took one of these runs down mid-R1 on 2026-08-21 -- re-running with KEEP=1
# carries on from the records already on disk rather than starting the clock
# again.
if [ "${KEEP:-0}" = "1" ] && [ -d "$T/out" ]; then
    echo "KEEP=1: reusing $T"
elif has_lane a || has_lane b; then
    rm -rf "$T"; mkdir -p "$T/bin" "$T/snp"
    cp "$SRC/06_simulations/abc/scripts/ccad/abc_diyabc.sh" "$SRC/06_simulations/abc/scripts/abc_build.py" "$T/"
    cp "$SRC/06_simulations/abc/files/design.json" "$T/"
    cp "$SRC/06_simulations/abc/files/snp/"*.snp "$T/snp/"
    cp "$BIN/diyabc" "$BIN/abcranger" "$T/bin/"
    chmod +x "$T/bin/diyabc" "$T/bin/abcranger" "$T/abc_diyabc.sh"
fi
# Always refresh the code, even under KEEP: the point of re-running is usually
# that the driver changed.
if [ -d "$T" ]; then
    cp "$SRC/06_simulations/abc/scripts/ccad/abc_diyabc.sh" "$SRC/06_simulations/abc/scripts/abc_build.py" "$T/"
    chmod +x "$T/abc_diyabc.sh"
fi

# ------------------------------------------------------------------ lane: A
if has_lane a; then
    hdr "LANE A -- correctness, all five stages"
    # Deliberately asymmetric so the per-scenario scaling is visible in the log:
    # the 150 floor bites on the 3-scenario stage (R4b) and not on the
    # 8-scenario ones (R4w/R4e/R4c), which should ask for more than twice as many.
    export NT=4 NREF=150 NREF_PER_SC=50 NTREE=100
    # A budget that will not fire. Lane A is asking whether the chain is
    # correct; whether the watchdog works is lane B's question, and mixing them
    # is what made the previous smoke test uninterpretable.
    export BATCH=25 WATCHDOG=1800 WATCHDOG_MAX=7200 MAXTRY=200 POLL=5
    ( cd "$T" && ./abc_diyabc.sh ) 2>&1 | tee "$T/smoke.log"

    hdr "LANE A verdict"
    printf '%-5s %-10s %-9s %-14s %-9s %s\n' stage scen. asked reftable_bytes winner post.
    fail=0
    for s in R1 R2 R3 R4w R4e R4c R4b; do
        d="$T/out/$s"
        nsc=$(grep -oE '"n_scenarios": *[0-9]+' "$d/stage_meta.json" 2>/dev/null | grep -oE '[0-9]+$' || echo "-")
        ask=$(grep -oE "$s: simulating [0-9]+" "$T/smoke.log" | grep -oE '[0-9]+$' | head -1 || echo "-")
        sz=$(stat -c%s "$d/reftable.bin" 2>/dev/null || echo 0)
        w=$(awk 'NR==2 {print $(NF-1)}' "$d/modelchoice_out.predictions" 2>/dev/null || echo "-")
        p=$(awk 'NR==2 {print $NF}' "$d/modelchoice_out.predictions" 2>/dev/null || echo "-")
        flag=""
        [ "$sz" -lt 1000 ] && { flag="  <-- EMPTY REFERENCE TABLE"; fail=1; }
        [ "$w" = "-" ] && { flag="$flag  <-- NO MODEL CHOICE"; fail=1; }
        printf '%-5s %-10s %-9s %-14s %-9s %s%s\n' "$s" "$nsc" "$ask" "$sz" "$w" "$p" "$flag"
    done

    echo
    echo "--- R1b must NOT appear ---"
    if [ -d "$T/out/R1b" ]; then echo "PROBLEM: R1b ran"; fail=1; else echo "ok, R1b absent"; fi

    echo "--- every core fed: -g must be >= -t ---"
    grep -hoE 'batch=[0-9]+|simulating [0-9]+ datasets \([0-9]+ scenarios' "$T/smoke.log" || true
    echo "  BATCH=$BATCH NT=$NT -> $([ "$BATCH" -ge "$NT" ] && echo ok || echo "PROBLEM: cores idle")"

    echo "--- reference tables must be COMPLETE, not merely non-empty ---"
    for s in R1 R2 R3 R4w R4e R4c R4b; do
        grep -h "$s: reference table verified" "$T/smoke.log" || { echo "  $s: NOT VERIFIED"; fail=1; }
    done
    [ "$fail" -eq 0 ] && echo "LANE A: PASS" || { echo "LANE A: FAIL"; exit 1; }
fi

# ------------------------------------------------------------------ lane: B
# The watchdog against the real binary. Lane A only shows it staying out of the
# way; this shows it doing its job. R1 is the cheap stage, so it is the one
# used here.
if has_lane b; then
    hdr "LANE B -- watchdog and resume vs the real DIYABC"
    D="$T/out/R1"
    [ -d "$D" ] || { echo "lane B needs lane A's R1 directory; run with LANES=\"a b\"" >&2; exit 2; }
    POLL=5
    # Both functions come out of the driver, so lane B tests what production
    # runs rather than a copy of it.
    # shellcheck disable=SC1090
    . <(awk '/^run_watchdogged\(\) \{/,/^\}/' "$T/abc_diyabc.sh")
    # shellcheck disable=SC1090
    . <(awk '/^reftable_nrec\(\) \{/,/^\}/' "$T/abc_diyabc.sh")

    W="$T/lane_b"; rm -rf "$W"; mkdir -p "$W"
    cp "$D/R1.snp" "$D/headerRF.txt" "$W/"
    "$T/bin/diyabc" -p "$W/" -n "t:4" > "$W/seed.log" 2>&1

    # B1 -- healthy run, short stall budget. Must NOT fire.
    rc=0
    run_watchdogged "$W/reftable.bin" 90 -- \
        "$T/bin/diyabc" -p "$W/" -r 200 -g 25 -m -t 4 > "$W/b1.log" 2>&1 || rc=$?
    n1=$(reftable_nrec "$W")
    echo "B1 healthy run, 90s stall budget: rc=$rc nrec=${n1:-0}   $([ "$rc" = 0 ] && [ "${n1:-0}" -ge 200 ] && echo PASS || echo FAIL)"

    # B2 -- wedge it on purpose. SIGSTOP is the closest safe stand-in for the
    # hang: alive, holding its file open, delivering nothing. SIGTERM will not
    # shift a stopped process, so this also exercises the SIGKILL fallback that
    # plain `timeout` without -k did not have.
    rm -f "$W"/*.bin; "$T/bin/diyabc" -p "$W/" -n "t:4;s:12345;f:1" >> "$W/seed.log" 2>&1
    ( sleep 25
      pid=$(pgrep -n -f "bin/diyabc -p $W/" || true)
      [ -n "$pid" ] && kill -STOP "$pid" && echo "  (harness stopped pid $pid)" ) &
    stopper=$!
    rc=0
    run_watchdogged "$W/reftable.bin" 60 -- \
        "$T/bin/diyabc" -p "$W/" -r 600 -g 25 -m -t 4 > "$W/b2.log" 2>&1 || rc=$?
    wait "$stopper" 2>/dev/null || true
    n2=$(stat -c%s "$W/reftable.bin" 2>/dev/null || echo 0)
    echo "B2 wedged run (SIGSTOP): rc=$rc partial_bytes=$n2   $([ "$rc" = 124 ] && [ "$n2" -gt 1000 ] && echo PASS || echo FAIL)"

    # B3 -- resume. The whole robustness story rests on this: a fresh
    # invocation must read what is on disk and top it up rather than start over.
    before=$(reftable_nrec "$W")
    rm -f "$W"/RNG_state_*.bin
    "$T/bin/diyabc" -p "$W/" -n "t:4;s:777;f:1" >> "$W/seed.log" 2>&1
    rc=0
    run_watchdogged "$W/reftable.bin" 300 -- \
        "$T/bin/diyabc" -p "$W/" -r 600 -g 25 -m -t 4 > "$W/b3.log" 2>&1 || rc=$?
    grep -m1 'rt.nrec' "$W/b3.log" || true
    after=$(reftable_nrec "$W")
    echo "B3 resume: ${before:-0} -> ${after:-0} of 600   $([ "${after:-0}" -gt "${before:-0}" ] && echo PASS || echo FAIL)"
fi

echo
echo "smoke test finished"
