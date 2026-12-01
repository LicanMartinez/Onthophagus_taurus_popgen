#!/bin/bash
# abc_watchdog_test.sh  unit test for the simulator watchdog in
# abc_diyabc.sh. Revision item G2.3, see admin_docs/PLAN.md WP3.
#
# WHY THIS EXISTS. The watchdog guards a 13-hour cluster job against a rare
# non-terminating draw in DIYABC, and its first version had the failure mode
# backwards: it wrapped DIYABC in `timeout $wd`, which kills the run every $wd
# seconds WHETHER OR NOT IT IS MAKING PROGRESS. Nothing caught that, because
# testing it end to end means waiting hours for a stage that is behaving
# normally. R3 -- 7h37m of simulation in job 406631 -- was reported "failed" by
# a smoke test while being perfectly healthy, and the same arithmetic says the
# production run would have died the same way after eight hours of real work.
#
# So the watchdog is tested here against a FAKE simulator instead: seconds, not
# hours, no DIYABC and no WSL, runnable on any machine. The function is read
# out of abc_diyabc.sh rather than copied, so the test cannot drift away
# from the code it is testing.
#
#   bash 06_simulations/abc/scripts/abc_watchdog_test.sh
set -uo pipefail

HERE="$(cd "$(dirname "$0")" && pwd)"
DRIVER="$HERE/abc_diyabc.sh"
[ -f "$DRIVER" ] || { echo "cannot find $DRIVER" >&2; exit 2; }

TD=$(mktemp -d)
trap 'rm -rf "$TD"' EXIT

# Pull the two functions straight out of the driver.
awk '/^run_watchdogged\(\) \{/,/^\}/' "$DRIVER" > "$TD/fn.sh"
grep -q '^run_watchdogged() {' "$TD/fn.sh" || { echo "run_watchdogged not found in driver" >&2; exit 2; }
awk '/^reftable_nrec\(\) \{/,/^\}/' "$DRIVER" >> "$TD/fn.sh"
grep -q '^reftable_nrec() {' "$TD/fn.sh" || { echo "reftable_nrec not found in driver" >&2; exit 2; }
POLL=1
# shellcheck disable=SC1090
. "$TD/fn.sh"

# fake_sim <file> <n> <interval> <exit> [stall_after]
# Appends a line every <interval>s, <n> times, then exits <exit>. With
# stall_after set it stops writing after that many lines but keeps running --
# the shape of the DIYABC hang: alive, busy, delivering nothing.
fake_sim() {
    local f="$1" n="$2" iv="$3" ec="$4" stall="${5:-999999}" i
    for ((i = 1; i <= n; i++)); do
        sleep "$iv"
        [ "$i" -le "$stall" ] && echo "record $i" >> "$f"
    done
    exit "$ec"
}
export -f fake_sim

FAILED=0
check() {
    if [ "$2" = "$3" ]; then printf '%-58s PASS\n' "$1"
    else printf '%-58s FAIL (got %s, want %s)\n' "$1" "$2" "$3"; FAILED=1; fi
}

# --- A -- THE REGRESSION. Slow but productive: 12 records at 1s each against a
# 4s budget. The wall-clock watchdog killed this three times over. A stall
# watchdog must let it finish, because it never stops delivering.
f="$TD/a.bin"; : > "$f"; S=$(date +%s); rc=0
run_watchdogged "$f" 4 -- bash -c "fake_sim '$f' 12 1 0" || rc=$?
E=$(date +%s)
check "slow but productive: survives a budget shorter than it" "$rc" "0"
check "slow but productive: allowed to run to the end" "$([ $((E - S)) -ge 11 ] && echo yes || echo no)" "yes"
check "slow but productive: delivered every record" "$(grep -c . "$f")" "12"

# --- B -- the hang: 3 records, then alive and busy forever.
f="$TD/b.bin"; : > "$f"; S=$(date +%s); rc=0
run_watchdogged "$f" 4 -- bash -c "fake_sim '$f' 60 1 0 3" || rc=$?
E=$(date +%s)
check "wedged run: killed, and reported as a stall" "$rc" "124"
check "wedged run: the records it did produce survive" "$(grep -c . "$f")" "3"
check "wedged run: killed promptly" "$([ $((E - S)) -lt 25 ] && echo yes || echo no)" "yes"

# --- C -- DIYABC's own exit status must survive the wrapper, because the
# caller distinguishes "stalled" (124, resume) from "exited" (check the count).
f="$TD/c.bin"; : > "$f"; rc=0
run_watchdogged "$f" 30 -- bash -c "fake_sim '$f' 3 1 3" || rc=$?
check "exit status passed through untouched" "$rc" "3"

# --- D -- nothing at all, ever. The 15h R4a probe, in miniature.
rc=0
run_watchdogged "$TD/d.bin" 4 -- bash -c "sleep 300" || rc=$?
check "never produces anything: killed" "$rc" "124"


# --- reftable_nrec ----------------------------------------------------------
# The completion check rests entirely on this, and its first version parsed the
# wrong thing: `diyabc -q` reads like an integrity check but is a concatenation
# action that never prints a record count, so the function returned 0 for every
# stage and would have made all five retry to exhaustion. The two layouts below
# are real files -- one from a completed run, one from a run the watchdog
# SIGKILLed mid-flight.
echo
nrec_case() {
    local name="$1" want="$2"; shift 2
    local d="$TD/nrec"; rm -rf "$d"; mkdir -p "$d"
    printf '%s\n' "$@" > "$d/reftable.log"
    check "reftable_nrec: $name" "$(reftable_nrec "$d")" "$want"
}
nrec_case "completed run (END / n)"        "100000" "END" "100000"
nrec_case "run in progress (OK / n / t)"   "175"    "OK" "175" "4 min 44 s "
nrec_case "zero records so far"            "0"      "OK" "0" "0 s"
rm -rf "$TD/nrec"; mkdir -p "$TD/nrec"
check "reftable_nrec: no reftable.log at all" "$(reftable_nrec "$TD/nrec")" "0"
nrec_case "unparseable second line"        "0"      "OK" "who knows" "x"

echo
if [ "$FAILED" -eq 0 ]; then echo "watchdog + nrec: ALL PASS"; else echo "watchdog + nrec: FAILURES"; fi
exit "$FAILED"
