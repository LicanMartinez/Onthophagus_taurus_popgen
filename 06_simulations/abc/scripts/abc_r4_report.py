#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Read an abcranger model-choice result the way the two gates require.

Both gates were being applied by hand, and both got misread on this project.
This script does them mechanically instead:

GATE A -- votes against the DESIGN'S OWN PRIOR (skill diyabc section 5c).
    The reference table holds roughly equal records per scenario, so the number
    of scenarios on each side of a question IS a prior. A vote share is only
    interpretable as `prior -> votes` movement, never on its own. Summing the
    votes of 15 scenarios out of 16 gave "some translocation = 0.962" on a
    prior of 0.936 -- almost all of it was counting classes, and a properly
    grouped forest put the movement in the OPPOSITE direction.

    With unbalanced groups the prior error rate flatters too, so per-class
    recall is printed next to it: a 2-group forest scored 0.035 while
    recalling the small group only 57% of the time.

GATE B -- prior-predictive adequacy on the WINNER ONLY (skill section 5b).
    A one-sided check on one scenario: does the winner fail badly? The losers
    are not required to fit and "fits better" is not evidence of a better
    model -- the forest already chose. Never rank scenarios by failure count.
    The p values are TWO-TAILED percentiles in [0,1], so a failure is
    p < 0.025 OR p > 0.975; ~5% are expected to fail under a model that fits.
    Broken down by statistic family and by population, because that breakdown
    is where the diagnosis lives.

Usage:
    python3 abc_r4_report.py --run 06_simulations/abc/files/R4.1/run
    python3 abc_r4_report.py --run 06_simulations/abc/files/R4j/run \\
                             --result 06_simulations/abc/files/R4j/groups/anyTransloc

`--run` is the directory holding reftabscen.txt (and prior_check.log, for gate
B). `--result` is where modelchoice_out.* live, when a restricted/grouped
forest wrote them somewhere else; it defaults to --run.
"""
from __future__ import print_function

import argparse
import collections
import io
import os
import re
import sys


# --- inputs ------------------------------------------------------------------

def read_scenario_counts(run):
    """scenario number -> records actually simulated. The ACTUAL counts, not
    the nominal NREF_PER_SC: DIYABC overshoots slightly and unevenly, and the
    prior we compare votes against has to be the real one."""
    p = os.path.join(run, "reftabscen.txt")
    out = collections.OrderedDict()
    if not os.path.exists(p):
        return out
    for line in io.open(p, encoding="utf-8"):
        m = re.match(r"\s*scenario\s+(\d+)\s+(\d+)\s+records", line)
        if m:
            out[int(m.group(1))] = int(m.group(2))
    return out


def read_predictions(result):
    """(votes, winner, posterior) from the first data row."""
    p = os.path.join(result, "modelchoice_out.predictions")
    rows = [l.split() for l in
            io.open(p, encoding="utf-8").read().strip().splitlines()]
    if len(rows) < 2:
        raise SystemExit("abc_r4_report: %s has no data row" % p)
    f = rows[1]
    return [float(x) for x in f[:-2]], int(f[-2]), float(f[-1])


def read_confusion(result):
    """(prior error rate, {predicted class -> [counts by true class]}).

    The matrix is FIXED-WIDTH and whitespace splitting silently glues adjacent
    columns whenever a count fills its field. A real row from a grouped run:

        predicted 2     16432 10863826612  0.283778

    "10863826612" is 108638 followed by 26612; split on whitespace it yields
    two counts where there are three, and every recall downstream is wrong.

    The header line is NOT a reliable guide to the data columns -- two-digit
    class labels shift it ("9     10     11") while the data stays on its
    grid -- so the grid is derived from a data row that has at least two
    unglued counts, and then every row is checked against its own
    class.error, which is computed from the true counts and so catches a bad
    slice immediately. If the check fails the row falls back to whitespace
    splitting and says so rather than returning silently wrong numbers.
    """
    p = os.path.join(result, "modelchoice_out.confusion")
    err, rows = None, collections.OrderedDict()
    if not os.path.exists(p):
        return err, rows

    lines = io.open(p, encoding="utf-8").read().splitlines()
    ncl = 0
    for line in lines:
        if "class.error" in line:
            ncl = len([t for t in line.split() if t != "class.error"])
            break

    body = []
    for line in lines:
        m = re.match(r"\s*Prior error rate:\s*([0-9.]+)", line)
        if m:
            err = float(m.group(1))
        m = re.match(r"(\s*predicted\s+\d+\s)", line)
        if m:
            body.append((int(re.search(r"\d+", line).group()), line, m.end(1)))

    # Grid: start at the first digit after the prefix, width from the gap to
    # the next unglued count.
    start = width = None
    for _, line, pe in body:
        k = pe
        while k < len(line) and line[k] == " ":
            k += 1
        toks = [mm for mm in re.finditer(r"\d+", line[k:])]
        if len(toks) >= 2 and start is None:
            start, width = k, toks[1].start()
            break
    if start is None:
        start, width = 16, 6

    for idx, line, _ in body:
        vals, ok = [], True
        for c in range(ncl):
            tok = line[start + c * width: start + (c + 1) * width].strip()
            if not tok.isdigit():
                ok = False
                break
            vals.append(int(tok))
        stated = None
        tail = line[start + ncl * width:].split()
        if tail:
            try:
                stated = float(tail[-1])
            except ValueError:
                stated = None
        if ok and stated is not None:
            tot = float(sum(vals))
            got = (tot - vals[idx - 1]) / tot if tot else 0.0
            ok = abs(got - stated) <= 1e-4
        if not ok:
            nums = [int(t) for t in re.findall(r"\d+", line) if t.isdigit()]
            vals = nums[1:1 + ncl]
            print("abc_r4_report: confusion row %d did not validate against "
                  "its class.error; fell back to whitespace splitting, so its "
                  "recall/precision may be wrong" % idx, file=sys.stderr)
        rows[idx] = vals
    return err, rows

def read_groups(result, n_classes):
    """The --groups spec as [[scenario, ...], ...], if this was a grouped run.

    abc_groups_R4.sh records the spec it used in groups.txt; without one, each
    model is assumed to be a single scenario in order.
    """
    p = os.path.join(result, "groups.txt")
    if os.path.exists(p):
        spec = io.open(p, encoding="utf-8").read().strip()
        if spec:
            return [[int(x) for x in g.split(",") if x.strip()]
                    for g in spec.split(";")]
    return [[k] for k in range(1, n_classes + 1)]


def read_pop_labels(run):
    """index -> name, from the .snp preamble (`; 1: Italy; 2: Spain; ...`)."""
    labels = {}
    for f in sorted(os.listdir(run)):
        if not f.endswith(".snp"):
            continue
        head = io.open(os.path.join(run, f), encoding="utf-8",
                       errors="replace").readline()
        for m in re.finditer(r"(\d+)\s*:\s*([^;]+)", head):
            labels[int(m.group(1))] = m.group(2).strip()
        if labels:
            break
    return labels


# --- gate A ------------------------------------------------------------------

def gate_a(counts, groups, votes, winner, post, err, conf):
    print("=" * 74)
    print("GATE A -- votes against the design's own prior")
    print("=" * 74)

    # The denominator is the records the FOREST actually saw, not the whole
    # table. A restricted run (--groups "1;9;13") trains on three scenarios,
    # so each group's prior is ~1/3 -- dividing by all 320036 records would
    # report a prior of 0.06 and turn an ordinary result into a spurious
    # "+0.30 movement".
    in_forest = set()
    for g in groups:
        in_forest.update(g)
    total = float(sum(counts[k] for k in counts if k in in_forest)) if counts else 0.0
    if not total:
        print("  no reftabscen.txt: cannot compute the design prior, and a")
        print("  vote share without it is not interpretable. Votes only:")
        print("  " + "  ".join("%.3f" % v for v in votes))
        return

    used = [counts[k] for k in counts if k in in_forest]
    print("  forest trained on %d records over %d of the table's %d scenarios"
          " (%d-%d each)"
          % (total, len(used), len(counts), min(used), max(used)))
    print()
    print("  %-5s %-26s %9s %9s %11s" % ("model", "scenarios", "prior", "votes",
                                         "movement"))
    worst = 0.0
    for i, g in enumerate(groups, start=1):
        pri = sum(counts.get(k, 0) for k in g) / total
        v = votes[i - 1] if i <= len(votes) else float("nan")
        mark = " <- winner" if i == winner else ""
        names = ",".join("S%d" % k for k in g)
        if len(names) > 26:
            names = names[:23] + "..."
        print("  %-5d %-26s %9.4f %9.3f %+11.3f%s"
              % (i, names, pri, v, v - pri, mark))
        worst = max(worst, abs(v - pri))
    print()
    print("  largest movement from prior: %.3f" % worst)
    if worst < 0.05:
        print("  ** the votes are indistinguishable from the design prior:")
        print("     the data is SILENT on this question, whatever the")
        print("     posterior looks like.")

    if err is not None:
        acc = 1 - err
        print()
        print("  prior error rate %.4f (accuracy %.3f) | posterior %.3f"
              % (err, acc, post))
        # The naive classifier always answers the largest group.
        naive = max(sum(counts.get(k, 0) for k in g) for g in groups) / total
        print("  naive 'always the biggest group' accuracy %.3f" % naive)
        if err > (1 - naive) * 0.8:
            print("  ** barely better than naive -- the low error is the class")
            print("     imbalance, not skill.")
        if post < acc - 0.1:
            print("  ** posterior %.3f is well below global accuracy %.3f: the"
                  % (post, acc))
            print("     observed data sits in a harder region than average,")
            print("     which is an adequacy warning, not a close contest.")

    if conf:
        print()
        print("  %-7s %9s %9s   (recall = of the true class, how much is found)"
              % ("class", "precision", "recall"))
        ncl = len(conf)
        col_tot = [sum(conf[r][c] for r in conf if c < len(conf[r]))
                   for c in range(ncl)]
        prec, rec = {}, {}
        for r in sorted(conf):
            row = conf[r]
            rt = float(sum(row))
            prec[r] = row[r - 1] / rt if rt else 0.0
            rec[r] = row[r - 1] / float(col_tot[r - 1]) if col_tot[r - 1] else 0.0
        # Flag RELATIVE to this forest, not against an absolute cut: in a
        # 16-way forest with OOB 0.45 every class is "poorly recalled" in
        # absolute terms, and a flag on all of them says nothing. What is
        # informative is which classes are unusually bad for THIS menu.
        mean_rec = sum(rec.values()) / float(len(rec))
        for r in sorted(conf):
            marks = []
            if r == winner:
                marks.append("winner")
            if rec[r] < 0.7 * mean_rec:
                marks.append("hard to recognise")
            if prec[r] > 1.25 * (sum(prec.values()) / float(len(prec))):
                marks.append("sink: absorbs other classes")
            flag = ("  ** " + ", ".join(marks)) if marks else ""
            print("  %-7d %9.3f %9.3f%s" % (r, prec[r], rec[r], flag))
        print()
        print("  mean recall across classes %.3f" % mean_rec)
        if winner in rec:
            print("  WINNER (model %d): recall %.3f, precision %.3f"
                  % (winner, rec[winner], prec[winner]))
            if prec[winner] < 0.6:
                print("  ** when this forest predicts the winning class it is")
                print("     right only %.0f%% of the time. The vote is a weak"
                      % (100 * prec[winner]))
                print("     instrument here whatever the posterior says.")


# --- gate B ------------------------------------------------------------------

STAT = re.compile(r"^([A-Za-z0-9]+?)_([0-9.]+)$")


def gate_b(run, winner, labels):
    print()
    print("=" * 74)
    print("GATE B -- prior-predictive adequacy, WINNER ONLY (scenario %d)" % winner)
    print("=" * 74)
    p = os.path.join(run, "prior_check.log")
    if not os.path.exists(p):
        print("  no prior_check.log in %s" % run)
        return

    fails, byfam, bypop, total = [], collections.Counter(), collections.Counter(), 0
    famtot = collections.Counter()
    for line in io.open(p, encoding="utf-8"):
        # Strip every parenthesised token: that removes the observed value and
        # the significance stars, leaving NAME p1 p2 ... pk.
        clean = re.sub(r"\([^)]*\)", " ", line).split()
        if len(clean) < 2:
            continue
        name = clean[0]
        m = STAT.match(name)
        if not m:
            continue
        try:
            ps = [float(x) for x in clean[1:]]
        except ValueError:
            continue
        if winner > len(ps):
            continue
        pv = ps[winner - 1]
        fam = m.group(1)
        pops = [int(x) for x in m.group(2).split(".") if x]
        total += 1
        famtot[fam] += 1
        # TWO-TAILED. A one-tailed count silently ignores every statistic whose
        # observed value sits ABOVE its simulated distribution.
        if pv < 0.025 or pv > 0.975:
            fails.append((name, pv))
            byfam[fam] += 1
            for q in pops:
                bypop[q] += 1

    if not total:
        print("  could not parse any statistic from %s" % p)
        return

    pct = 100.0 * len(fails) / total
    print("  %d/%d = %.1f%% outside the 95%% predictive interval (expect ~5%%)"
          % (len(fails), total, pct))
    verdict = ("passes" if pct <= 10 else
               "marginal" if pct <= 20 else "FAILS BADLY")
    print("  verdict: %s" % verdict)
    print("  (this is a one-sided gate on the winner. Do NOT compare it to the")
    print("   other scenarios' columns -- the forest already chose.)")

    print()
    print("  by statistic family:")
    for fam in sorted(famtot, key=lambda f: -byfam[f]):
        if byfam[fam]:
            print("    %-8s %3d/%-3d  %5.1f%%"
                  % (fam, byfam[fam], famtot[fam],
                     100.0 * byfam[fam] / famtot[fam]))
    print()
    print("  by population (a failing statistic counts for each population it")
    print("  names, so these sum to more than the failure count):")
    for q in sorted(bypop, key=lambda k: -bypop[k]):
        print("    %-3d %-22s %3d" % (q, labels.get(q, "?"), bypop[q]))

    within = [f for f in fails if "_" in f[0] and "." not in f[0].split("_")[1]]
    print()
    print("  %d of the %d failures are WITHIN-population statistics%s"
          % (len(within), len(fails),
             ": " + ", ".join(n for n, _ in within[:8]) if within else ""))
    if within:
        print("  ** within-population failures mean a population's own size or")
        print("     history is wrong, not the relationships between them.")


def main():
    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--run", required=True,
                    help="directory with reftabscen.txt and prior_check.log")
    ap.add_argument("--result", default=None,
                    help="directory with modelchoice_out.* (default: --run)")
    ap.add_argument("--no-gate-b", action="store_true",
                    help="skip the adequacy gate (e.g. for a grouped run, whose"
                         " prior_check columns belong to the ungrouped menu)")
    a = ap.parse_args()

    run = a.run
    result = a.result or run
    for d in (run, result):
        if not os.path.isdir(d):
            raise SystemExit("abc_r4_report: no such directory: %s" % d)

    votes, winner, post = read_predictions(result)
    counts = read_scenario_counts(run)
    groups = read_groups(result, len(votes))
    err, conf = read_confusion(result)
    labels = read_pop_labels(run)

    print()
    print("run    : %s" % run)
    print("result : %s" % result)
    print("winner : model %d, posterior %.3f" % (winner, post))
    print()
    gate_a(counts, groups, votes, winner, post, err, conf)
    if not a.no_gate_b and len(groups) == len(counts):
        gate_b(run, winner, labels)
    elif not a.no_gate_b:
        print()
        print("GATE B skipped: this is a grouped run (%d groups over %d"
              " scenarios)." % (len(groups), len(counts)))
        print("  prior_check.log has one column per SCENARIO, so run the gate")
        print("  against the ungrouped result instead.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
