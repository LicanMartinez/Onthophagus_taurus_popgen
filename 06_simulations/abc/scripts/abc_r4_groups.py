#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Derive the --groups specs for R4's conditional sub-rounds from the header.

Once external sources left R4's menu, the per-deme sub-rounds stopped being
separate rounds: each is a SUBSET of the 16 joint topologies R4.1 simulates, so
it is answered by restricting the forest (abcranger --groups) to that subset of
the same reference table. This script works out which scenario numbers those
are, by reading the generated header rather than by anyone typing them out --
the numbering comes from an enumeration and a hand-kept table would rot the
first time it changed.

  R4.2<d>  the focal deme's source, with the other two held at Italy. Three
           scenarios: Italy, or either of the other two demes.
  R4.3<d>  the same question with the background set to R4.2's answers, and
           CYCLE PRUNING: if Canberra is fixed as descending from West, the
           menu for West cannot offer West<-Canberra. A deme whose menu prunes
           down to one scenario has no question left and is skipped.

Every posterior these produce is CONDITIONAL on the background its sub-round
freezes, the way R2's is conditional on R1's winner. R4.3 in particular fixes
the direction of the arrows it is not asking about -- which is exactly the
question the joint round leaves unresolved -- so it checks that a configuration
is a fixed point and cannot identify which deme was the beachhead.

Usage:
  # R4.2: the three sub-rounds, backgrounds all Italy
  python3 abc_r4_groups.py --header 06_simulations/abc/files/R4.1/headerRF.txt

  # R4.3: backgrounds from R4.2's answers, written as child=parent
  python3 abc_r4_groups.py --header ... --fix West=East --fix Canberra=West \\
                           --fix East=Italy

Prints one `name=spec` argument per line, ready to pass to abc_groups_R4.sh.
"""
from __future__ import print_function

import argparse
import collections
import io
import re
import sys

DEMES = ("West", "East", "Canberra")
ITALY = "Italy"
# Edge-time parameters are named t<parent><child> with "i" standing for Italy
# (see build_R41), so the letter after "t" identifies the parent.
LETTER = {"W": "West", "E": "East", "C": "Canberra"}


def read_topologies(path):
    """scenario number -> {deme: parent}, parsed from the merge events."""
    cur, out = None, collections.OrderedDict()
    for line in io.open(path, encoding="utf-8"):
        m = re.match(r"^scenario (\d+)", line)
        if m:
            cur = int(m.group(1))
            out[cur] = {}
            continue
        f = line.split()
        if cur is None or len(f) < 4 or f[1] != "merge":
            continue
        t = f[0]
        # `tm` closes Spain into Italy and is not part of the Australian
        # topology; every deme edge is t<parent><child> with a deme letter last.
        if len(t) != 3 or t[2] not in LETTER:
            continue
        out[cur][LETTER[t[2]]] = ITALY if t[1] == "i" else LETTER[t[1]]
    return out


def find(topos, parent_map):
    for k, t in topos.items():
        if t == parent_map:
            return k
    return None


def makes_cycle(parent_map):
    for d in DEMES:
        seen, cur = set(), d
        while cur != ITALY:
            if cur in seen:
                return True
            seen.add(cur)
            cur = parent_map[cur]
    return False


def menu(topos, focal, background):
    """(scenario, source) pairs for `focal`, given the fixed background."""
    out = []
    for src in (ITALY,) + tuple(d for d in DEMES if d != focal):
        pm = dict(background)
        pm[focal] = src
        if makes_cycle(pm):
            continue
        k = find(topos, pm)
        if k is None:
            print("  ! no scenario for %s" % pm, file=sys.stderr)
            continue
        out.append((k, src))
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--header", required=True,
                    help="headerRF.txt of the joint round (R4.1 or R4j)")
    ap.add_argument("--fix", action="append", default=[], metavar="CHILD=PARENT",
                    help="background edge, e.g. West=East. Demes left unfixed "
                         "default to Italy, which is the R4.2 background.")
    ap.add_argument("--families", action="store_true",
                    help="emit the two COARSE questions as genuine grouped "
                         "forests instead of per-deme sub-rounds (see below)")
    ap.add_argument("--prefix", default=None,
                    help="name prefix for the emitted specs (default: R4.2 with "
                         "no --fix, R4.3 with)")
    a = ap.parse_args()

    topos = read_topologies(a.header)
    if len(topos) != 16:
        print("abc_r4_groups: expected 16 scenarios, found %d" % len(topos),
              file=sys.stderr)
        return 2

    fixed = {}
    for spec in a.fix:
        if "=" not in spec:
            print("abc_r4_groups: --fix wants CHILD=PARENT, got %r" % spec,
                  file=sys.stderr)
            return 2
        c, p = spec.split("=", 1)
        if c not in DEMES or (p != ITALY and p not in DEMES):
            print("abc_r4_groups: unknown deme in %r (use %s / %s)"
                  % (spec, "/".join(DEMES), ITALY), file=sys.stderr)
            return 2
        fixed[c] = p

    if a.families:
        # The two coarse questions, as REAL grouped forests.
        #
        # Why this is not the same as aggregating the 16-way confusion matrix
        # after the fact, and why it matters: summing the observed votes of the
        # 15 non-star scenarios gives "some translocation = 0.962", but under a
        # forest that voted uniformly across 16 classes that sum would already
        # be 15/16 = 0.938. Almost the whole number is an artefact of how many
        # classes sit on that side of the question. A forest TRAINED on the
        # grouped labels votes on the question itself, so its vote share is
        # interpretable and its OOB error is the error for that question.
        n_italy = collections.defaultdict(list)
        for k, t in topos.items():
            n_italy[sum(1 for v in t.values() if v == ITALY)].append(k)

        star = n_italy[3]
        rest = sorted(k for k in topos if k not in star)
        print("# anyTransloc  group 1 = the star (no translocation), "
              "group 2 = every other topology", file=sys.stderr)
        print("anyTransloc=%s;%s" % (",".join(map(str, sorted(star))),
                                     ",".join(map(str, rest))))

        print("# nFromItaly   how many demes came straight from Italy: "
              "3 / 2 / 1", file=sys.stderr)
        for n in (3, 2, 1):
            print("#     %d of 3: %s" % (n, ",".join("S%d" % k
                                                     for k in sorted(n_italy[n]))),
                  file=sys.stderr)
        print("nFromItaly=%s" % ";".join(
            ",".join(str(k) for k in sorted(n_italy[n])) for n in (3, 2, 1)))

        # WHICH DEME WAS THE BEACHHEAD -- the fine question, posed properly.
        #
        # Restricted to the nine topologies with exactly ONE arrival from
        # Italy (which is what nFromItaly supports), grouped by which deme
        # received it. Three groups of three: BALANCED, so any movement from
        # the 1/3 prior is real -- unlike anyTransloc, whose 1-against-15 split
        # drove the small class's recall to 0.109 and made its vote share
        # mostly imbalance.
        #
        # The grouping is the point, not just the restriction. Within a group
        # the three scenarios differ in what happened AFTER the arrival (who
        # founded whom downstream); merging them tells the forest to ignore
        # that and learn only which deme took the Italian founders. That
        # marginalisation happens at TRAINING time, which is the whole
        # difference from summing the votes of a finer run afterwards -- the
        # error that inflated "some translocation" to 0.962 against a 0.936
        # prior.
        #
        # Conditional on one arrival, and reported that way, like every other
        # round in this chain (R2 on R1's winner, R3 on R1+R2).
        head = collections.defaultdict(list)
        for k, t in topos.items():
            src = [d for d in DEMES if t[d] == ITALY]
            if len(src) == 1:
                head[src[0]].append(k)
        if all(len(head[d]) for d in DEMES):
            print("# beachhead    given ONE arrival, which deme received it",
                  file=sys.stderr)
            for d in DEMES:
                print("#     %-9s %s" % (d, ",".join("S%d" % k
                                                     for k in sorted(head[d]))),
                      file=sys.stderr)
            print("beachhead=%s" % ";".join(
                ",".join(str(k) for k in sorted(head[d])) for d in DEMES))
        return 0

    prefix = a.prefix or ("R4.3" if fixed else "R4.2")
    letter = {"West": "w", "East": "e", "Canberra": "c"}

    for focal in DEMES:
        background = dict((d, fixed.get(d, ITALY)) for d in DEMES if d != focal)
        m = menu(topos, focal, background)
        bg = ", ".join("%s<-%s" % (d, background[d]) for d in sorted(background))
        if len(m) < 2:
            print("# %s%s skipped: the background (%s) prunes its menu to %d "
                  "scenario(s) -- no question left"
                  % (prefix, letter[focal], bg, len(m)), file=sys.stderr)
            continue
        print("# %s%s  background: %s" % (prefix, letter[focal], bg),
              file=sys.stderr)
        for k, src in m:
            print("#     %s <- %-8s = S%d" % (focal, src, k), file=sys.stderr)
        print("%s%s=%s" % (prefix, letter[focal],
                           ";".join(str(k) for k, _ in m)))
    return 0


if __name__ == "__main__":
    sys.exit(main())
