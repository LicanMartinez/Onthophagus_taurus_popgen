#!/bin/bash
# abc_diyabc.sh  DIYABC-RF model choice, 4 nested rounds, on CCAD/Serafin
# Revision item G2.3 (Molecular Ecology resubmission). See admin_docs/PLAN.md WP3.
#
# WHY ONE JOB AND NOT SIX. Each round is conditioned on the WINNER of the
# previous one, so the rounds cannot be submitted as independent jobs and the
# header for round k+1 does not exist until round k has been scored. This
# script therefore runs the whole chain inside a single allocation and rebuilds
# the header between rounds by calling 06_simulations/abc/scripts/abc_build.py (stdlib Python 3,
# precisely so it runs on a cluster with no R).
#
# Chain:  R1 -> R2 -> R3 -> {R4w, R4e, R4c, R4b}
#         (R1b retired 2026-08-20: out-of-bag error 0.49. R4a retired
#          2026-09-07, replaced by R4w/R4e/R4c: per-deme Australian source,
#          one sub-round per metapopulation, instead of one round asking
#          purely about relationships among the three demes. See abc_design.R,
#          abc_build.py and admin_docs/notes_wp3_abc_state.md section 6.6.6.)
#         R4w/R4e/R4c need no earlier winner (see NEEDS_WINNER in
#         abc_build.py); R4b is conditioned on R3. All four are independent of
#         each other and run last, in any order.
#
# Per stage, four steps:
#   1. seed init      diyabc -p <dir> -n "t:<NT>"
#   2. locus fit      the header declares how many <A> loci to use; DIYABC
#                     recounts them after dropping monomorphic sites and
#                     ABORTS with the corrected number. That is not a failure
#                     mode to paper over -- it is the only place the true
#                     usable count is reported -- so we parse it and retry.
#   3. reftable       diyabc -p <dir> -r N -g 100 -m -t NT
#   4. model choice   abcranger -h headerRF.txt -r reftable.bin
#                               -b statobs_fixed.txt -o modelchoice_out
#
# TWO GOTCHAS PAID FOR DURING VALIDATION (2026-08-11), both silent killers:
#
#  a) The working directory must contain ONLY headerRF.txt. If header.txt is
#     also present, diyabc builds the reference table from *that* one (1
#     summary statistic, the cheap prior-check header) while abcranger is
#     handed the 50-statistic headerRF.txt, and the run dies hours later on a
#     statistic-count mismatch. The 2024 GUI runs hid this by renaming files.
#
#  b) abcranger CANNOT PARSE SCIENTIFIC NOTATION in the statobs file. diyabc
#     writes the observed statistics as 5.281073446327683e-01; abcranger stops
#     tokenising at the exponent and reports "wrong number of summary
#     statistics in statobs file" -- which reads like a header/scenario bug and
#     is not one. Every statobs is rewritten to fixed decimal below. Verified:
#     the same reftable that fails with the e-notation file succeeds with the
#     reformatted one.
#
# Model checking (MANDATORY, PLAN.md WP3): between steps 3 and 4 the DIYABC
# "prior check" action (-d a:pl) writes pcaloc1_ACP.txt -- the PCA of simulated
# summary statistics with the observed data set projected into it. It READS the
# reference table, so it has to come after step 3, not before. If the
# observation falls outside the simulated cloud, the winning model is not a
# model of these data and the votes mean nothing. `prior_check.log` (the
# `-d a:pl` text output) is what the canonical per-round pipeline actually
# reads -- a two-tailed p per summary statistic, parsed as described in
# admin_docs/notes_wp3_abc_state.md section 6.3. (The single big job's own
# `abc_modelchoice.R`, which read `pcaloc1_ACP.txt` instead, is retired --
# see zz_legacy/monolithic/.)
#
# NOT run automatically by run_all.R -- it needs the cluster. Submit with:
#   sbatch abc_ccad.slurm          (from ~/ccad_jobs/ot_abc on Serafin;
#                                      see admin_docs/pipeline.md)
#
# Inputs (staged to the cluster by the caller):
#   design.json, snp/<stage>.snp, abc_build.py, diyabc, abcranger
# Outputs: <stage>/modelchoice_out.*  <stage>/pcaloc1_ACP.txt
#          <stage>/reftable.bin       <stage>/n_loci_used.txt   out/winners.txt

set -euo pipefail

# --- Settings (keep in sync with config.R$params) -------------------------
NT="${SLURM_CPUS_PER_TASK:-${NT:-64}}"   # threads
NREF="${NREF:-100000}"                   # params$abc_n_reftable (floor per stage)
NREF_PER_SC="${NREF_PER_SC:-25000}"      # draws each SCENARIO must get
NTREE="${NTREE:-1000}"                   # params$abc_n_trees
NOISE=5                                  # abcranger noise columns (its default)

# Watchdog for the simulator. DIYABC v1.1.54 can enter a non-terminating loop
# on a rare prior draw: the 2026-08-21 smoke test spent 15h at 100% CPU inside
# a 100-record probe that takes 50s, on a header byte-identical to one that
# runs fine, and the draw was never reproduced in 300 further records. Hunting
# a needle that may be one in many thousands is the wrong response -- a
# 150,000-record production run would meet it repeatedly whatever its exact
# frequency -- so the run is made to survive it instead.
#
# Two properties of DIYABC measured on 2026-08-21 make that safe:
#   -g N delivers records to reftable.bin a batch at a time, so killing a hung
#        run costs at most N records instead of everything. (With the old
#        -g 100, the 15h run left a 60-byte header and nothing else.)
#   a fresh invocation RESUMES: it reads reftable.bin, reports rt.nrec=<what is
#        already there> and tops up to -r, with a new RNG state that steps past
#        the bad draw.
# Verified: -r 100 -g 10 killed at 15s left 10 records on disk; the next
# invocation reported rt.nrec=10 and completed the remaining 90.
#
# WHAT THE BUDGET MEANS, AND WHY IT CHANGED (2026-08-21, second pass).
# The first version of this watchdog wrapped DIYABC in `timeout $wd`, which
# kills the run every $wd seconds WHETHER OR NOT IT IS MAKING PROGRESS. The
# budget only grew when a whole window produced nothing, so a healthy stage
# never grew it and simply got killed over and over until it ran out of
# retries. That is not hypothetical: R3 took 7h37m of simulation in job 406631,
# which at the old 900s budget is ~31 kills against a limit of 40 -- and it is
# why the local smoke test "failed" R3 on attempt 4 while R3 was perfectly
# healthy. WATCHDOG is now a STALL budget, enforced by watching reftable.bin
# grow (see run_watchdogged), so a run that is delivering records is never
# interrupted no matter how long it legitimately takes.
#
# BATCH is -g, and -g IS THE PARALLEL BATCH SIZE, not merely a flush interval:
# the DIYABC CLI documents it as "number of particles simulated in a single
# batch (loop-size)". With -g below -t most of the cores have nothing to do, so
# the batch is floored at the thread count below. It also explains the 101% CPU
# seen during the 15h hang: one pathological record holds up its whole batch
# while every other thread idles.
BATCH="${BATCH:-${FLUSH:-100}}"          # -g: parallel batch AND flush unit
[ "$BATCH" -lt "$NT" ] && BATCH="$NT"    # never leave threads with no work
POLL="${POLL:-15}"                       # seconds between progress polls
WATCHDOG="${WATCHDOG:-600}"              # seconds with NO NEW RECORDS before a kill
WATCHDOG_MAX="${WATCHDOG_MAX:-7200}"     # stage is declared dead past this budget
MAXTRY="${MAXTRY:-200}"                  # absolute backstop on attempts per stage

ROOT="$(cd "$(dirname "$0")" && pwd)"
DIYABC="${DIYABC:-$ROOT/bin/diyabc}"
ABCRANGER="${ABCRANGER:-$ROOT/bin/abcranger}"
BUILD="${BUILD:-$ROOT/abc_build.py}"
DESIGN="${DESIGN:-$ROOT/design.json}"
# Serafin's compute nodes have no system python3 (the login node does, which is
# exactly the sort of difference that only shows up after the job starts). The
# miniforge install in $HOME is visible from the nodes, so point at it.
PYTHON="${PYTHON:-$(command -v python3 || echo "$HOME/miniforge3/bin/python3")}"
[ -x "$PYTHON" ] || { echo "no usable python3 (tried: $PYTHON)" >&2; exit 127; }
SNPDIR="${SNPDIR:-$ROOT/snp}"
OUT="${OUT:-$ROOT/out}"

mkdir -p "$OUT"
WINNERS="$OUT/winners.txt"
: > "$WINNERS"

log() { echo "[$(date '+%F %T')] $*"; }

# --- run_watchdogged <growing-file> <stall-budget> -- <cmd...> ---------------
# Runs <cmd> in the background and watches <growing-file>. Kills it ONLY if the
# file has not gained a single byte for <stall-budget> seconds; a run that keeps
# delivering records is never interrupted, however long it takes. Returns the
# command's own exit status, or 124 if the watchdog fired.
#
# Kills by the PID it started and nothing else. `pkill -f diyabc` matches this
# driver too -- it is named abc_diyabc.sh -- and has already taken down one
# smoke test in progress.
run_watchdogged() {
    local target="$1" budget="$2"; shift 2
    if [ "${1:-}" = "--" ]; then shift; fi
    "$@" &
    local pid=$! rc=0 size now last_size last_grow waited
    last_size=$(stat -c%s "$target" 2>/dev/null || echo 0)
    last_grow=$(date +%s)
    while :; do
        sleep "$POLL"
        if ! kill -0 "$pid" 2>/dev/null; then
            wait "$pid" || rc=$?
            return "$rc"
        fi
        size=$(stat -c%s "$target" 2>/dev/null || echo 0)
        now=$(date +%s)
        if [ "$size" -gt "$last_size" ]; then
            last_size="$size"; last_grow="$now"
        elif [ "$((now - last_grow))" -ge "$budget" ]; then
            # SIGTERM first so DIYABC can run its "I will try to save current
            # RNGs' states" handler, then SIGKILL: a process wedged in a
            # non-terminating simulation loop may never reach that handler,
            # which is why plain `timeout` without -k was not enough.
            kill -TERM "$pid" 2>/dev/null || true
            for waited in 1 2 3 4 5 6; do
                sleep 5
                kill -0 "$pid" 2>/dev/null || break
            done
            kill -KILL "$pid" 2>/dev/null || true
            wait "$pid" 2>/dev/null || true
            return 124
        fi
    done
}

# --- reftable_nrec <dir> -----------------------------------------------------
# How many records the reference table actually holds. DIYABC rewrites
# reftable.log at every flush and puts the count on LINE 2 in both of the
# states that file has -- "OK / <n> / <elapsed>" while a run is in progress and
# "END / <n>" once it has delivered everything -- and the value survives a
# SIGKILL. Verified 2026-08-21 on a watchdog-killed run: line 2 said 175 and
# reftable.bin held exactly 175 records' worth of bytes (39432 = 60 header +
# 175 x 225).
#
# NOT `diyabc -q`. That flag reads like an integrity check and is not one: it
# is a concatenation action that looks for reference-table fragments to merge,
# prints "aucun fichier trouve" and exits 1 without ever reporting a count.
# (The "verification de l'integrite de la table de reference / nrec = N" lines
# come from the START of a reference-table run, not from -q.) A first version
# of this function parsed -q and would have returned 0 for every stage, making
# each one retry until it ran out of attempts.
#
# Prints 0 when the count cannot be read, so an unreadable table is retried
# rather than accepted.
reftable_nrec() {
    local n
    n=$(sed -n '2{s/^[[:space:]]*\([0-9][0-9]*\)[[:space:]]*$/\1/p;}' \
        "$1/reftable.log" 2>/dev/null || true)
    echo "${n:-0}"
}

# --- winner_of <stage> -------------------------------------------------------
# abcranger writes modelchoice_out.predictions as a two-line file: a header row
# of column names and one row of votes ending in "<selected model> <post proba>".
winner_of() {
    local pred="$OUT/$1/modelchoice_out.predictions"
    awk 'NR==2 { print $(NF-1) }' "$pred"
}
posterior_of() {
    local pred="$OUT/$1/modelchoice_out.predictions"
    awk 'NR==2 { print $NF }' "$pred"
}

# --- run_stage <stage> [--winner S=k ...] ------------------------------------
run_stage() {
    local stage="$1"; shift
    local dir="$OUT/$stage"

    # -- stage-level resume ---------------------------------------------------
    # A stage that already has its votes is done, and re-running it costs hours
    # for a result that is already on disk. This is what makes the promise in
    # abc_ccad.slurm true -- "a job that hits the wall clock still leaves
    # every completed round on disk, and the chain can be resumed instead of
    # restarted" -- which the driver did not previously honour: every
    # invocation started again from R1, and the locus-count probe wipes
    # *.bin on its way past, so even the half-built table of the stage that was
    # interrupted was thrown away.
    #
    # RESUME=0 forces every stage to be recomputed. Use it whenever the design
    # or the priors have changed, because nothing here checks that the results
    # on disk were produced by the current header.
    if [ "${RESUME:-1}" = "1" ] && [ -s "$dir/modelchoice_out.predictions" ]; then
        local done_w done_p
        done_w=$(winner_of "$stage" 2>/dev/null || true)
        done_p=$(posterior_of "$stage" 2>/dev/null || true)
        if [ -n "$done_w" ]; then
            printf '%s\t%s\t%s\n' "$stage" "$done_w" "$done_p" >> "$WINNERS"
            log "=== stage $stage: already done (scenario $done_w, p=$done_p) - REUSING, set RESUME=0 to recompute ==="
            return 0
        fi
    fi

    log "=== stage $stage ==="

    "$PYTHON" "$BUILD" --design "$DESIGN" --stage "$stage" --outdir "$OUT" "$@"
    cp "$SNPDIR/$stage.snp" "$dir/"
    # Gotcha (a): keep the 1-statistic header out of the way of the reference
    # table run. It is preserved under a name diyabc does not look for.
    [ -f "$dir/header.txt" ] && mv "$dir/header.txt" "$dir/header_priorcheck.txt.keep"

    # -- locus-count fit ------------------------------------------------------
    # Up to 5 attempts; each failure hands back the exact number of loci to
    # subtract. Converges in one step in practice.
    # The probe's EXIT CODE IS NOT A USABLE SIGNAL. On the 5-population R3 stage
    # DIYABC simulated all 100 requested datasets ("Number of valid loci 973455"
    # = 100 x 9735, exactly), wrote the first-records file, and still exited
    # non-zero with no error text at all. Keying the retry on the exit status
    # therefore aborts a stage that is perfectly healthy. What we actually care
    # about is the one message that carries information -- the corrected locus
    # count -- so we key on that and let the real reference-table run below be
    # the thing that decides whether the stage works.
    local attempt declared drop probe_rc probe_n probe_g probe_ok=0
    # -r must not go below ~100 or the simulator (v1.1.54) segfaults, which
    # looks like a header bug and is not one.
    probe_n=$(( BATCH > 100 ? BATCH : 100 ))
    # The probe needs its OWN batch size, smaller than its record count. With
    # -g equal to -r the probe delivers everything in a single flush at the very
    # end, so reftable.bin sits at 44 bytes for the whole run and the stall
    # watchdog has nothing to watch -- which quietly turns its budget back into
    # a cap on total duration, the exact bug being fixed everywhere else here.
    # Quartering it gives the detector something to see partway through, and
    # still keeps every thread fed (floor at NT). Small -g is safe: measured
    # down to -g 2, no segfault.
    probe_g=$(( probe_n / 4 ))
    [ "$probe_g" -lt "$NT" ] && probe_g="$NT"
    [ "$probe_g" -gt "$probe_n" ] && probe_g="$probe_n"
    # RESUME-AWARE HERE TOO (2026-09-13, the other half of the 2026-09-09 fix).
    # This probe's own loop unconditionally did `rm -f "$dir"/*.bin` on every
    # attempt -- which runs BEFORE the reference-table step's resume check
    # further down even gets a chance, so a genuine partial reftable.bin from
    # an earlier session was still being thrown away on every restart. Caught
    # 2026-09-13: R4c's table went 33700 -> 100 records across a restart of
    # job 298888, because the probe ran again and wiped it first. The fixed
    # locus count from a prior session is cached in n_loci_used.txt (survives
    # the wipe, it is not a *.bin file); if it is there AND a reftable.bin
    # already exists, skip resimulating the probe and just REPLAY that same
    # correction onto the header abc_build.py just regenerated (fresh every
    # restart, at the ORIGINAL declared count) -- reproducing byte-for-byte
    # the header the existing reftable.bin was built under, rather than
    # rediscovering it and destroying that table to do so.
    if [ "${RESUME:-1}" = "1" ] && [ -s "$dir/n_loci_used.txt" ] && [ -s "$dir/reftable.bin" ]; then
        local fixed
        fixed=$(cat "$dir/n_loci_used.txt")
        declared=$(grep -oE '^[0-9]+ <A>' "$dir/headerRF.txt" | grep -oE '^[0-9]+')
        if [ "$declared" != "$fixed" ]; then
            sed -i "s/^${declared} <A>/${fixed} <A>/" "$dir/headerRF.txt"
            sed -i "s/^${declared} <A>/${fixed} <A>/" "$dir/header_priorcheck.txt.keep"
        fi
        probe_ok=1
        log "$stage: locus count already confirmed at $fixed from a previous session - skipping probe (RESUME=1), reftable.bin preserved"
    else
        for attempt in 1 2 3 4 5; do
            rm -f "$dir"/*.bin "$dir"/*.snpbin.txt
            "$DIYABC" -p "$dir/" -n "t:$NT" > "$dir/seed_init.log" 2>&1
            # A real (if tiny) reference-table run is the only way to make DIYABC
            # commit to a locus count.
            # Watchdogged for the same reason as the reference table below: this
            # probe is exactly where the 2026-08-21 smoke test hung for 15 hours.
            probe_rc=0
            run_watchdogged "$dir/reftable.bin" "$WATCHDOG" -- \
                "$DIYABC" -p "$dir/" -r "$probe_n" -g "$probe_g" -t "$NT" \
                > "$dir/locus_fit.log" 2>&1 || probe_rc=$?
            drop=$(grep -oE 'elimination of [0-9]+ monomorphic' "$dir/locus_fit.log" \
                   | grep -oE '[0-9]+' | head -1 || true)
            if [ -z "$drop" ]; then
                # No correction to make -- but "no correction" and "killed before it
                # could say so" are different things, and only the first one means
                # the count is settled. The monomorphic message is printed while the
                # .snp is being read, long before any simulation, so a stalled probe
                # that never emitted it is a stall, not a clean bill of health.
                if [ "$probe_rc" -eq 124 ]; then
                    log "$stage: locus probe stalled for ${WATCHDOG}s (attempt $attempt) - retrying with a fresh draw"
                    rm -f "$dir"/RNG_state_*.bin
                    continue
                fi
                log "$stage: locus count accepted on attempt $attempt"
                probe_ok=1
                break
            fi
            declared=$(grep -oE '^[0-9]+ <A>' "$dir/headerRF.txt" | grep -oE '^[0-9]+')
            local fixed=$((declared - drop))
            log "$stage: DIYABC dropped $drop monomorphic loci; $declared -> $fixed"
            sed -i "s/^${declared} <A>/${fixed} <A>/" "$dir/headerRF.txt"
            sed -i "s/^${declared} <A>/${fixed} <A>/" "$dir/header_priorcheck.txt.keep"
        done
        if [ "$probe_ok" -ne 1 ]; then
            # Every attempt stalled, so the declared locus count was never
            # confirmed. Not fatal on its own -- the reference-table run below is
            # the thing that decides whether the stage works -- but it must not
            # pass silently, because it means this stage is either very slow or
            # meeting the non-terminating draw often, and both change how to read
            # whatever comes next.
            log "$stage: WARNING locus probe never completed in $attempt attempts; locus count is UNCONFIRMED"
        fi
        echo "$(grep -oE '^[0-9]+ <A>' "$dir/headerRF.txt" | grep -oE '^[0-9]+')" \
            > "$dir/n_loci_used.txt"
    fi

    # -- reference table ------------------------------------------------------
    # RESUME-AWARE ACROSS A WHOLE-JOB RESTART, not just the in-loop watchdog
    # retries below. Discovered 2026-09-09: Mulatona preempted job 298044
    # twice inside 24h (another user's job array outranking ours on fairshare
    # after we had already burned CPU time), and every restart re-executes
    # this script from the top -- which used to `rm -f "$dir"/*.bin`
    # UNCONDITIONALLY here, discarding however many records the previous
    # attempt had built (confirmed: the second restart's count, 21760 after
    # 68 minutes, matched a from-zero rate, not 15680-already-banked plus new
    # records). DIYABC already supports resuming a partial reftable.bin (see
    # the skill note: a fresh invocation reads it, reports rt.nrec=<n>, and
    # tops up to -r) -- the driver was just never letting it. Safe to trust an
    # existing table here because the header that built it is regenerated
    # deterministically from the same design.json/abc_build.py on every
    # restart of an unchanged job; if the design ever changes between
    # restarts, submit with RESUME=0 to force the clean wipe.
    if [ "${RESUME:-1}" = "1" ] && [ -s "$dir/reftable.bin" ]; then
        log "$stage: reftable.bin already holds $(reftable_nrec "$dir") records - resuming instead of restarting (RESUME=1)"
        rm -f "$dir"/RNG_state_*.bin
        "$DIYABC" -p "$dir/" -n "t:$NT;s:$RANDOM;f:1" > "$dir/seed_init.log" 2>&1
    else
        rm -f "$dir"/*.bin
        "$DIYABC" -p "$dir/" -n "t:$NT" > "$dir/seed_init.log" 2>&1
    fi
    # Reference-table depth is what each SCENARIO gets, not what the stage
    # gets. R1 has 4 scenarios and R4w/R4e/R4c have 8; at a fixed total the
    # 8-scenario stage would give the forest 50% fewer examples per class to
    # learn from -- and that is the stage where telling the classes apart is
    # hardest, not easiest. Scale the table so every scenario is drawn the
    # same number of times, with $NREF as a floor so small stages are not
    # shrunk.
    local nsc nref_stage
    nsc=$(grep -oE '"n_scenarios": *[0-9]+' "$dir/stage_meta.json" | grep -oE '[0-9]+$')
    nref_stage=$((NREF_PER_SC * nsc))
    [ "$nref_stage" -lt "$NREF" ] && nref_stage="$NREF"
    log "$stage: simulating $nref_stage datasets ($nsc scenarios x $NREF_PER_SC) on $NT threads"
    : > "$dir/reftable_run.log"
    # Progress is tracked by the SIZE of reftable.bin rather than by parsing the
    # log: it is monotonic, unambiguous, and does not depend on which of
    # DIYABC's several record counters is being printed at the time.
    local tries=0 completed=0 prevsize=-1 cursize nrec rc wd prev_wd
    wd="$WATCHDOG"
    while [ "$tries" -lt "$MAXTRY" ]; do
        tries=$((tries + 1))
        rc=0
        # `|| rc=$?` keeps set -e from aborting the script here. run_watchdogged
        # returns 124 only when reftable.bin went a whole budget without gaining
        # a byte; anything else is DIYABC's own exit status.
        run_watchdogged "$dir/reftable.bin" "$wd" -- \
            "$DIYABC" -p "$dir/" -r "$nref_stage" -g "$BATCH" -m -t "$NT" \
            >> "$dir/reftable_run.log" 2>&1 || rc=$?
        if [ "$rc" -ne 124 ]; then
            # DIYABC returned on its own -- which is NOT the same as "delivered
            # what was asked for". A mid-run failure lands here too, and the
            # previous version accepted whatever truncated table it left behind
            # as long as the file was over 1000 bytes, handing abcranger fewer
            # draws than the design calls for without a word. The record count
            # is the only thing that settles it.
            nrec=$(reftable_nrec "$dir")
            if [ "$nrec" -ge "$nref_stage" ]; then
                completed=1; break
            fi
            log "$stage: DIYABC exited with status $rc holding $nrec/$nref_stage records (attempt $tries) - resuming"
            prevsize=$(stat -c%s "$dir/reftable.bin" 2>/dev/null || echo 0)
        else
            cursize=$(stat -c%s "$dir/reftable.bin" 2>/dev/null || echo 0)
            prev_wd="$wd"
            if [ "$cursize" -gt "$prevsize" ]; then
                # Records landed since the last fire, so the budget is workable
                # for this stage and the kill just interrupted the rare
                # non-terminating draw. That is the intended path; do not
                # inflate the budget for it.
                log "$stage: stalled ${prev_wd}s at ${cursize}b (attempt $tries) - progress since last fire, reseeding and resuming"
            else
                # A whole budget with no new records AND nothing gained since
                # the previous fire either. Either the stage needs longer than
                # ${prev_wd}s to turn out one batch of $BATCH, or it is truly
                # stuck -- indistinguishable from one observation. Doubling
                # separates them: a slow stage eventually fits a batch, a stuck
                # one never does and hits the ceiling.
                wd=$((wd * 2))
                log "$stage: stalled ${prev_wd}s with NO new records (attempt $tries) - doubling budget to ${wd}s"
                if [ "$wd" -gt "$WATCHDOG_MAX" ]; then
                    log "$stage: FAILED - no records produced even with a ${prev_wd}s budget"
                    tail -25 "$dir/reftable_run.log"; return 1
                fi
            fi
            prevsize="$cursize"
        fi
        # Reseed for the retry. Three details, each of which broke this once:
        #   f:1  DIYABC REFUSES to re-initialise over an existing
        #        RNG_state_*.bin -- "Some files saving the RNG states already
        #        exist. Use f flag if you want to overwrite it." -- and exits 1.
        #   s:   an explicit, different seed. The point of the retry is to draw
        #        a DIFFERENT parameter stream; repeating the same one would just
        #        walk back into the same non-terminating draw. (Verified
        #        2026-08-21: two inits give different RNG states and different
        #        first records, so a fresh stream really is fresh.)
        #   || true  set -e would otherwise abort the whole run here, which is
        #        precisely how the first two versions of this watchdog died.
        rm -f "$dir"/RNG_state_*.bin
        "$DIYABC" -p "$dir/" -n "t:$NT;s:$((RANDOM + tries * 7919 + 1));f:1" \
            >> "$dir/seed_init.log" 2>&1 || true
    done
    # `completed` rather than the attempt counter. The loop breaks on success,
    # so testing `tries -ge MAXTRY` here reported a stage that finished on its
    # last allowed attempt as a failure.
    if [ "$completed" -ne 1 ]; then
        log "$stage: FAILED - exhausted $MAXTRY attempts at $(reftable_nrec "$dir")/$nref_stage records"
        tail -25 "$dir/reftable_run.log"; return 1
    fi
    if [ "$tries" -gt 1 ]; then
        log "$stage: reference table completed after $tries attempt(s) past the watchdog"
    fi
    # This, not the exit code, is the real check: abcranger cannot do anything
    # with a short reference table, and a 44-byte file is a header with zero
    # records. The count comes from reftable.log -- see reftable_nrec.
    nrec=$(reftable_nrec "$dir")
    if [ "$nrec" -lt "$nref_stage" ]; then
        log "$stage: FAILED - reference table holds $nrec of $nref_stage records. Last lines:"
        tail -25 "$dir/reftable_run.log"; return 1
    fi
    log "$stage: reference table verified at $nrec records"

    # -- model checking: PCA of simulated vs observed summary statistics ------
    # MUST come after the reference table, not before: the -d a:pl action reads
    # reftable.bin and exits with "fichier reftable.bin vide" if it is run on an
    # empty directory. Writes pcaloc1_ACP.txt -- the principal-component space
    # of the simulated summary statistics with the observed dataset projected
    # into it. If the observation sits outside the cloud its own scenarios
    # generate, no candidate model describes these data and the votes below are
    # a choice among wrong answers. `prior_check.log` (this step's stdout) is
    # what gets parsed into an explicit pass/fail per round -- see the note
    # above `-d a:pl` earlier in this file.
    "$DIYABC" -p "$dir/" -d "a:pl" -t "$NT" > "$dir/prior_check.log" 2>&1 \
        || log "$stage: WARNING model-check PCA returned non-zero (see prior_check.log)"

    # -- gotcha (b): statobs must be fixed decimal, not e-notation -------------
    awk 'NR==3 { for (i = 1; i <= NF; i++) printf "%18.10f", $i; print ""; next }
         { print }' "$dir/statobs.txt" > "$dir/statobs_fixed.txt"

    # -- random forest model choice -------------------------------------------
    log "$stage: growing $NTREE trees"
    ( cd "$dir" && "$ABCRANGER" \
        --header headerRF.txt --reftable reftable.bin --statobs statobs_fixed.txt \
        --output modelchoice_out --ntree "$NTREE" --threads "$NT" \
        --noisecolumns "$NOISE" ) > "$dir/abcranger.log" 2>&1

    local w p
    w=$(winner_of "$stage"); p=$(posterior_of "$stage")
    printf '%s\t%s\t%s\n' "$stage" "$w" "$p" >> "$WINNERS"
    log "$stage: winner = scenario $w (posterior probability $p)"
}

# --- The chain ---------------------------------------------------------------
# STAGES selects which rounds actually run, and WIN_<stage> pins the winner of
# a round that is NOT being re-run. Together they let one round be redesigned
# and resent without recomputing the rounds it is conditioned on -- which is
# the normal case, not the exception: R2 was rebuilt on 2026-08-31 with six
# candidate sources while R1's answer (scenario 4, posterior 0.633, job
# 407707) was already settled and had passed its adequacy check.
#
# Pinning is not the same as the stage-level RESUME above. RESUME reuses a
# result found on disk in THIS output tree; WIN_<stage> supplies a number for a
# stage whose output tree is somewhere else entirely, or on another cluster.
STAGES="${STAGES:-R1 R2 R3 R4.1 R4w R4e R4c R4j R4b R5}"

wants() { case " $STAGES " in *" $1 "*) return 0 ;; *) return 1 ;; esac; }

# The pinned winner if there is one, else whatever this tree already holds.
# Never fatal: a stage that is not running and was not pinned simply yields an
# empty string, and only the stages that need it will complain.
resolve() {
    local v
    eval "v=\${WIN_$1:-}"
    if [ -n "$v" ]; then echo "$v"; return 0; fi
    winner_of "$1" 2>/dev/null || true
}

log "stages requested: $STAGES"

if wants R1; then run_stage R1; fi
W1=$(resolve R1)

if wants R2; then
    [ -n "$W1" ] || { echo "R2 needs the R1 winner: run R1 or set WIN_R1" >&2; exit 2; }
    run_stage R2 --winner "R1=$W1"
fi
W2=$(resolve R2)

if wants R3; then
    [ -n "$W1" ] && [ -n "$W2" ] || { echo "R3 needs R1 and R2 winners" >&2; exit 2; }
    run_stage R3 --winner "R1=$W1" --winner "R2=$W2"
fi
W3=$(resolve R3)

for d in R4w R4e R4c; do
    if wants "$d"; then run_stage "$d"; fi
done

# R4.1: the canonical joint model of the three Australian demes, and the only
# R4 round that simulates anything. Takes no --winner: its 16 topologies are the
# complete rooted space by Cayley, fixed by design rather than parameterised by
# an earlier round, so NEEDS_WINNER is empty. R4.2 and R4.3 are NOT stages --
# with external sources out of the menu they are subsets of these 16, obtained
# by running abcranger --groups over this same reference table. See
# abc_groups_R4.sh.
if wants R4.1; then run_stage R4.1; fi

# R4j: the 4-population predecessor of R4.1, superseded 2026-09-15 but still
# runnable. Its winner fails the adequacy gate at 29.7% because dropping Spain
# left Italy with no structure at all; R4.1 puts Spain back in the DATA (never
# in the menu) for exactly that reason.
if wants R4j; then run_stage R4j; fi

if wants R4b; then
    [ -n "$W1" ] && [ -n "$W3" ] || { echo "R4b needs R1 and R3 winners" >&2; exit 2; }
    run_stage R4b --winner "R1=$W1" --winner "R3=$W3"
fi

# R5: what happened inside North America -- one introduction or two, and if one,
# at which end. Takes no --winner even though it is conceptually downstream of
# R3: the source arm is hardcoded as Australia aggregated (R3's own answer), not
# parameterised by a winner, so NEEDS_WINNER is empty. See build_R5.
if wants R5; then run_stage R5; fi

log "requested stages complete"
cat "$WINNERS"
