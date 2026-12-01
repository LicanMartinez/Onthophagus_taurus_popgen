#!/usr/bin/env python3
# abc_build.py  Generate DIYABC-RF headers, .snp subsets and fastsimcoal2
#                  templates for the 4 nested demographic rounds.
#
# Revision items G2.3 (DIYABC-RF model choice) and G2.4 (fsc2 parameter
# estimation), Molecular Ecology resubmission. See admin_docs/PLAN.md WP3.
#
# WHY PYTHON AND NOT R. Rounds R2..R4 are *conditioned on the winner of the
# previous round*, and the rounds run unattended on CCAD (Serafin), which has
# no R installation. The header for round k+1 therefore has to be built on the
# cluster, between two SLURM steps, from the winner that round k just picked.
# This module is stdlib-only Python 3.6 so it runs identically on the cluster
# and on the local Windows/WSL side. `abc_design.R` is the R entry point:
# it materialises the design JSON from `config.R$params` and calls this.
#
# DIYABC header.txt / headerRF.txt grammar, reverse-engineered from the 2024
# legacy runs (results/_legacy_monolithic/DIYABC/diyabc_Eur_*/header.txt) and
# verified against them:
#
#   <snp file name>
#   <Nparam> parameters and <Nstat> summary statistics
#   <blank>
#   <K> scenarios: <L1> <L2> ...      # L_k = number of BODY LINES of scenario k
#   scenario k [<prior>] (<P_k>)      # P_k = number of PARAMETERS used by k
#   <body lines>
#   <blank>
#   historical parameters priors (<Nparam>,<Ncond>)
#   <name> <N|T|A> UN[min,max,0.0,0.0]
#   <condition lines>                 # exactly Ncond of them
#   DRAW UNTIL
#   <blank>
#   loci description (1)
#   <nloci> <A> G1 from 1
#   <blank>
#   group summary statistics (<Nstat>)
#   group G1 (<Nstat>)
#   <stat lines>
#
# Event grammar used below:
#   "0 sample i"          sample population i at time 0
#   "t merge i j"         j coalesces into i at t (i survives)
#   "t split i j k r"     i originates at t from j (proportion r) and k (1-r)
#   "t varNe i N"         population i changes effective size to N at t
#
# GHOST POPULATIONS. A population that appears in the leading Ne line but has
# no "sample" event is an unsampled ("ghost") source. The real sources of both
# invasions were never sampled, so modelling one explicitly is the only way to
# bound that confounding rather than assume it away (PLAN.md WP3).
#
# Usage:
#   python3 abc_build.py --design design.json --stage R1 --outdir <dir>
#   python3 abc_build.py --design design.json --stage R2  --outdir <dir> \
#           --winner R1=3 --winner R1b=1
#
# Outputs per stage: <outdir>/<stage>/{header.txt, headerRF.txt, stage_meta.json}.
# The fastsimcoal2 side is NOT generated here -- see fsc2_build.py, which
# builds the fsc2 model from the R2/R3 winners over the three populations that
# actually have an observed joint SFS.

import argparse
import json
import io
import os
import sys

# --------------------------------------------------------------------------
# Summary statistics blocks (DIYABC SNP, "IndSeq" mode)
# --------------------------------------------------------------------------
# header.txt gets a single cheap statistic (it is only used for the prior /
# data check pass); headerRF.txt gets the full set the random forest votes on.


def _pairs(pops):
    return ["%d.%d" % (a, b) for i, a in enumerate(pops) for b in pops[i + 1:]]


def _triplets(pops):
    """All (focal, other1, other2) triplets, DIYABC 'a.b.c' notation."""
    out = []
    n = len(pops)
    for i in range(n):
        for j in range(n):
            for k in range(j + 1, n):
                if j != i and k != i:
                    out.append("%d.%d.%d" % (pops[i], pops[j], pops[k]))
    return out


def _unordered_triplets(pops):
    out = []
    n = len(pops)
    for i in range(n):
        for j in range(i + 1, n):
            for k in range(j + 1, n):
                out.append("%d.%d.%d" % (pops[i], pops[j], pops[k]))
    return out


# Cap on the number of summary statistics.
#
# THIS IS NOT A DIYABC LIMIT. An earlier version of this file claimed it was,
# on the strength of "118 works, 235 does not". That was a coincidence of two
# rounds differing in several things at once. Measured properly on Serafin
# (2026-08-11), holding scenarios and data fixed and varying only the statistic
# count:
#
#     R3 @ 119 / 118 / 114 / 110 / 100 statistics -> 44-byte table, every time
#     R2 @ 118 and @ 105 statistics              -> 51 KB and 46 KB tables
#
# R2 at 121 total columns builds; R3 at 121 total columns does not. Same width,
# opposite outcome, so neither the statistic count nor the record width is the
# constraint. R3's real problem was a malformed scenario (see build_R3).
#
# The cap is kept as a deliberate STATISTIC-SELECTION choice, not a workaround:
# the triplet block grows as O(n^3) and mostly duplicates what the pairwise
# Fst/Nei block already says, while every added statistic dilutes the random
# forest's variable importance. Raise it freely if a round wants the full set.
#
# Overridable: OT_ABC_MAX_SUMSTATS=9999 python3 abc_build.py ...
MAX_SUMSTATS = int(os.environ.get("OT_ABC_MAX_SUMSTATS", "150"))


def sumstats_block(n_sampled, focal=None):
    """SNP summary-statistic set for `n_sampled` sampled populations.

    Mirrors the 50-statistic block of the 2024 legacy 3-population run and
    generalises it: within-population (ML1p, HWm/v, FST1m/v), pairwise
    (ML2p, HBm/v, FST2m/v, NEIm/v) and triplet (AMLm/v, FST3m/v, F3m/v).

    The triplet statistics grow as O(n^3) and are what breaks the cap above, so
    for five populations they are pruned rather than the set being truncated
    arbitrarily. What is kept is F3, restricted to triplets whose FOCAL
    population is one of `focal` (the invaded ranges). That is a considered
    choice, not a convenience: F3 IS the admixture test, and the rounds that
    need five populations are exactly the ones asking whether an invasive
    population is admixed between a native source and an unsampled ghost.
    AML and FST3 are dropped there; the pairwise Fst/Nei block already carries
    the topology signal they duplicate.
    """
    pops = list(range(1, n_sampled + 1))
    single = " ".join(str(p) for p in pops)
    pair = " ".join(_pairs(pops))
    lines = [
        ("ML1p", single),
        ("ML2p", pair),
        ("HWm", single), ("HWv", single),
        ("HBm", pair), ("HBv", pair),
        ("FST1m", single), ("FST1v", single),
        ("FST2m", pair), ("FST2v", pair),
        ("NEIm", pair), ("NEIv", pair),
    ]

    def total(ls):
        return sum(len(a.split()) for _, a in ls)

    if n_sampled >= 3:
        ordt = _triplets(pops)
        unot = _unordered_triplets(pops)
        full = lines + [
            ("AMLm", " ".join(ordt)), ("AMLv", " ".join(ordt)),
            ("FST3m", " ".join(unot)), ("FST3v", " ".join(unot)),
            ("F3m", " ".join(ordt)), ("F3v", " ".join(ordt)),
        ]
        if total(full) <= MAX_SUMSTATS:
            lines = full
        else:
            # Keep only F3 on the focal populations' triplets.
            keep = focal or pops[-2:]
            sub = [t for t in ordt if int(t.split(".")[0]) in keep]
            lines = lines + [("F3m", " ".join(sub)), ("F3v", " ".join(sub))]
            if total(lines) > MAX_SUMSTATS:
                raise SystemExit(
                    "abc_build: %d summary statistics exceeds the DIYABC "
                    "reference-table limit (~%d); prune further"
                    % (total(lines), MAX_SUMSTATS))

    body = ["%s %s" % (name, args) for name, args in lines]
    return body, total(lines)


# --------------------------------------------------------------------------
# Scenario construction
# --------------------------------------------------------------------------

class Scenario(object):
    """One DIYABC historical scenario.

    `ne_line` is the leading list of current-Ne parameter names (one entry per
    population, ghosts included). `events` are the body lines after it.
    `params` maps parameter name -> (type, lo, hi) and is used to build the
    union prior block; `conditions` are inter-parameter constraints.
    """

    def __init__(self, ne_names):
        self.ne_names = list(ne_names)
        self.events = []
        self.used = []          # parameter names used, in first-use order

    def sample(self, pop):
        self.events.append("0 sample %d" % pop)
        return self

    def merge(self, t, into, what):
        self.events.append("%s merge %d %d" % (t, into, what))
        self._use(t)
        return self

    def split(self, t, derived, src1, src2, rate):
        self.events.append("%s split %d %d %d %s" % (t, derived, src1, src2, rate))
        self._use(t)
        self._use(rate)
        return self

    def varne(self, t, pop, ne):
        self.events.append("%s varNe %d %s" % (t, pop, ne))
        self._use(t)
        self._use(ne)
        return self

    def _use(self, name):
        if name not in self.used:
            self.used.append(name)

    def body(self):
        return [" ".join(self.ne_names)] + self.events

    def n_params(self):
        names = set(self.ne_names) | set(self.used)
        return len(names)


def render_header(snp_file, scenarios, priors, conditions, n_loci,
                  sumstat_lines, n_stat):
    """Assemble a DIYABC header from parts. Returns the file text."""
    n_param = len(priors)
    out = [snp_file,
           "%d parameters and %d summary statistics" % (n_param, n_stat),
           ""]
    line_counts = " ".join(str(len(s.body())) for s in scenarios)
    out.append("%d scenarios: %s" % (len(scenarios), line_counts))
    prior_w = round(1.0 / len(scenarios), 4)
    for i, s in enumerate(scenarios, start=1):
        out.append("scenario %d [%s] (%d)" % (i, prior_w, s.n_params()))
        out.extend(s.body())
    out.append("")
    out.append("historical parameters priors (%d,%d)" % (n_param, len(conditions)))
    for name, spec in priors:
        # design.json carries (type, lo, hi) in files written before
        # 2026-08-20 and (type, lo, hi, dist) since. Default to uniform so an
        # older design.json still builds rather than failing obscurely.
        typ, lo, hi = spec[0], spec[1], spec[2]
        dist = spec[3] if len(spec) > 3 else "UN"
        # Admixture rates need real precision: rendering 0.01/0.99 with one
        # decimal gives 0.0/1.0, a prior that allows a zero-contribution
        # "admixture" and segfaults the DIYABC simulator rather than erroring.
        if typ == "A":
            fmt = "%s %s %s[%.4f,%.4f,0.0,0.0]"
        else:
            fmt = "%s %s %s[%.1f,%.1f,0.0,0.0]"
        out.append(fmt % (name, typ, dist, lo, hi))
    out.extend(conditions)
    out.append("DRAW UNTIL")
    out.append("")
    out.append("loci description (1)")
    out.append("%d <A> G1 from 1" % n_loci)
    out.append("")
    out.append("group summary statistics (%d)" % n_stat)
    out.append("group G1 (%d)" % n_stat)
    out.extend(sumstat_lines)
    out.append("")
    # TRAILING COLUMN-NAME LINE -- NOT OPTIONAL.
    # This is the reference table's header row: "scenario", every parameter,
    # then every summary statistic expanded to its per-population name. DIYABC
    # v1.1.54 does not parse it, it SEGFAULTS if it is absent -- after printing
    # "apres buildMutParam" and no error at all. Bisected against the 2024
    # legacy header on 2026-08-11; that header has the line and works, the
    # identical header without it crashes.
    cols = ["scenario"] + [n for n, _ in priors]
    for line in sumstat_lines:
        parts = line.split()
        cols += ["%s_%s" % (parts[0], a) for a in parts[1:]]
    out.append(" ".join(cols))
    return "\n".join(out) + "\n"


def order_priors(scenarios, prior_defs):
    """Union of parameters over scenarios, in a stable order, with priors."""
    seen = []
    for s in scenarios:
        for n in s.ne_names + s.used:
            if n not in seen:
                seen.append(n)
    missing = [n for n in seen if n not in prior_defs]
    if missing:
        raise SystemExit("abc_build: no prior defined for: %s" % ", ".join(missing))
    return [(n, prior_defs[n]) for n in seen]


# --------------------------------------------------------------------------
# The four rounds
# --------------------------------------------------------------------------
# Population indices are per stage and are fixed by the .snp file that
# abc_design.R writes for that stage (see design.json["stages"]).

def native_topology(sc, tm1, tm2, which):
    """Append the winning native-range topology (Spain=1, France=2, Italy=3).

    The four candidates are the ones already coded in the 2024 monolith
    (zz_legacy/monolithic/OT_popgen_3.qmd:1963-2079) and re-run here at a larger
    reference-table size.
    """
    if which == 1:      # (Spain,France) sister, Italy outgroup
        sc.merge(tm1, 1, 2).merge(tm2, 1, 3)
    elif which == 2:    # (Italy,France) sister, Spain outgroup
        sc.merge(tm1, 3, 2).merge(tm2, 1, 3)
    elif which == 3:    # (Italy,Spain) sister, France outgroup  <- 2024 winner
        sc.merge(tm1, 3, 1).merge(tm2, 3, 2)
    elif which == 4:    # France of admixed Italian + Spanish origin
        sc.split(tm1, 2, 3, 1, "rs").merge(tm2, 1, 3)
    else:
        raise SystemExit("abc_build: unknown native topology %r" % which)
    return sc


def build_R1(d):
    """R1 - native-range topology. 3 sampled populations, no ghost."""
    scs = []
    for top in (1, 2, 3, 4):
        s = Scenario(["N1", "N2", "N3"])
        s.sample(1).sample(2).sample(3)
        native_topology(s, "tm1", "tm2", top)
        scs.append(s)
    return scs, ["tm2>tm1"]


def build_R1b(d, win):
    """R1b - Ne change history, under the R1 winning topology.

    S1 constant | S2 recent per-population change | S3 ancestral change |
    S4 both. Deliberately simpler (and identifiable) than the 2024 varNe set,
    whose out-of-bag error was 38% -- i.e. it could not actually tell its four
    scenarios apart.
    """
    top = win["R1"]
    scs = []

    s1 = Scenario(["N1", "N2", "N3"]).sample(1).sample(2).sample(3)
    native_topology(s1, "tm1", "tm2", top)
    scs.append(s1)

    s2 = Scenario(["N1", "N2", "N3"]).sample(1).sample(2).sample(3)
    s2.varne("tv1", 1, "Na1").varne("tv1", 2, "Na2").varne("tv1", 3, "Na3")
    native_topology(s2, "tm1", "tm2", top)
    scs.append(s2)

    s3 = Scenario(["N1", "N2", "N3"]).sample(1).sample(2).sample(3)
    native_topology(s3, "tm1", "tm2", top)
    s3.varne("tanc", _root_pop(top), "Nanc")
    scs.append(s3)

    s4 = Scenario(["N1", "N2", "N3"]).sample(1).sample(2).sample(3)
    s4.varne("tv1", 1, "Na1").varne("tv1", 2, "Na2").varne("tv1", 3, "Na3")
    native_topology(s4, "tm1", "tm2", top)
    s4.varne("tanc", _root_pop(top), "Nanc")
    scs.append(s4)

    return scs, ["tm2>tm1", "tm1>tv1", "tanc>tm2"]


def _root_pop(top):
    """Population index that survives to the root under a given topology."""
    return {1: 1, 2: 1, 3: 3, 4: 1}[top]


# Posterior of the NATIVE round, from which R2 inherits its backbone.
# abcranger --chosenscen 4 --noob 2000 over the corrida-2 R1 reference table
# (job 407707 on Serafin; estimation job 297675 on Mulatona). Median [90% CI]:
#
#   rs   0.845 [0.265, 0.971]   NMAE 0.225  NMSE 0.043   <- the one identified
#   tm1    814 [ 517,   2449]   NMAE 1.272
#   tm2   7454 [1252,  29375]   NMAE 1.330
#   N1/N2/N3                    NMAE >= 1.339            <- NOT identified
#
# Narrowing exactly these three -- and NOT the Ne's -- is what took the native
# round's prior check from 16.0% of summary statistics outside the 95%
# predictive interval to 2.0%, i.e. to the nominal rate, with every
# between-population statistic passing. Narrowing the Ne's as well went the
# wrong way, to 8.0%, and broke FST1m_1/2/3, which had passed before: the
# vagueness of an unidentified posterior is represented by leaving the prior
# WIDE, not by boxing it into a flat interval the data never supported.
# See admin_docs/notes_wp3_abc_state.md sections 6.3 and 6.4.
#
# CAVEAT carried forward knowingly: tm1's posterior lower bound (517) sits on
# its prior floor (500), so that edge is the prior's, not the data's.
R1_POSTERIOR = {
    "rs":  ("A", 0.265, 0.971, "UN"),
    "tm1": ("T", 517.0, 2449.0, "LU"),
    "tm2": ("T", 1252.0, 29375.0, "LU"),
}


def build_R2(d, win):
    """R2 - source of the Australian invasion. Six candidate sources.

    Spain=1 France=2 Italy=3 Australia=4 ghost=5 pool=6 (5 and 6 unsampled).

      S1  Italy alone                      S4  Italy + Spain
      S2  Spain alone                      S5  Italy + ghost
      S3  ghost alone                      S6  Italy + Spain + ghost

    ITALY IS IN EVERY ADMIXED SOURCE. Not an assumption of convenience: Nei
    distance Italy-Australia is 0.0039 against 0.0393 for Spain-Australia, an
    order of magnitude, so a mixture with no Italian component is already
    excluded by the data and spending scenarios on it buys nothing. The pure
    single-source scenarios S2 and S3 stay in as controls precisely so that
    exclusion is demonstrated by the votes rather than asserted here.

    S6 IS THE DOCUMENTED HISTORY. The 1965-1975 program shipped stock from
    Spain, Italy, Greece and Turkey; the ghost is Greece/Turkey, unsampled.
    A design without S6 forces a three-source truth through a two-source model
    and biases whichever rate it does estimate. Its cost is one extra Ne and
    one extra rate; the cost of leaving it out is a re-run of the whole round.

    THE FOUNDING BOTTLENECK IS IDENTICAL IN ALL SIX (varNe on Australia at tb,
    to Nb), so the contrast between scenarios is purely one of source. That is
    the R4a lesson: a founder resize that differs across topologies makes the
    vote about the resize instead of about the question.

    READ THIS ROUND AS ESTIMATION, NOT AS A VOTE. S4/S5/S6 are generalisations
    of S1 (they contain it at rate -> 1), so the forest cannot cleanly separate
    them from it, exactly as scenario 2 and scenario 4 could not be separated
    in R1. The answer that means something is the admixture rate estimated
    under the winning mixture, not the posterior probability of the model.
    """
    top = win["R1"]
    root = _root_pop(top)
    ne_n = ["N1", "N2", "N3", "N4"]                # no unsampled population
    ne_g = ["N1", "N2", "N3", "N4", "Ng"]          # + ghost
    ne_p = ["N1", "N2", "N3", "N4", "Ng", "Np"]    # + ghost + transient pool
    scs = []

    def base(ne):
        s = Scenario(ne)
        s.sample(1).sample(2).sample(3).sample(4)
        s.varne("tb", 4, "Nb")       # founding bottleneck, IDENTICAL everywhere
        return s

    # -- single-source ------------------------------------------------------
    s1 = base(ne_n)                                  # S1  Italy
    s1.merge("ti", 3, 4)
    native_topology(s1, "tm1", "tm2", top)
    scs.append(s1)

    s2 = base(ne_n)                                  # S2  Spain
    s2.merge("ti", 1, 4)
    native_topology(s2, "tm1", "tm2", top)
    scs.append(s2)

    s3 = base(ne_g)                                  # S3  ghost
    s3.merge("ti", 5, 4)
    native_topology(s3, "tm1", "tm2", top)
    s3.merge("tg", root, 5)
    scs.append(s3)

    # -- two-source mixtures ------------------------------------------------
    s4 = base(ne_n)                                  # S4  Italy + Spain
    s4.split("ti", 4, 3, 1, "ra")
    native_topology(s4, "tm1", "tm2", top)
    scs.append(s4)

    s5 = base(ne_g)                                  # S5  Italy + ghost
    s5.split("ti", 4, 3, 5, "ra")
    native_topology(s5, "tm1", "tm2", top)
    s5.merge("tg", root, 5)
    scs.append(s5)

    # -- three-source mixture ------------------------------------------------
    # `split` DISSOLVES the derived population looking backwards, so serial
    # pulses cannot be stacked onto one index: a three-way mixture needs a
    # transient pool. Pop 6 exists only between ti and ti2 -- the consignment
    # as it was assembled before shipping -- and carries its own Ne because
    # DIYABC demands one per declared population.
    s6 = base(ne_p)                                  # S6  Italy + Spain + ghost
    s6.split("ti", 4, 3, 6, "ra")        # Australia = ra Italy + (1-ra) pool
    s6.split("ti2", 6, 1, 5, "rb")       # pool = rb Spain + (1-rb) ghost
    native_topology(s6, "tm1", "tm2", top)
    s6.merge("tg", root, 5)
    scs.append(s6)

    # CONDITION COVERAGE -- deliberate, and checked at build time by
    # condition_coverage() below, which prints the scenarios each line reaches.
    #   ti>tb    tm1>ti   tm2>tm1   all six (every scenario declares tb/ti/tm*)
    #   tg>tm2   S3,S5,S6 -- exactly the scenarios that HAVE a ghost
    #   ti2>ti   S6 only  -- the pool predates the shipment that drew from it
    #   tg>ti2   S6 only  -- the ghost must still exist when the pool forms.
    #                        Implied by the priors (ti2<=150, tg>=1000) but
    #                        stated DIRECTLY anyway: a chain through tm1/tm2 is
    #                        what silently failed to reach R4a's star
    #                        topologies. Redundant conditions cost nothing.
    conditions = ["ti>tb", "tm1>ti", "tm2>tm1", "tg>tm2", "ti2>ti", "tg>ti2"]

    overrides = dict(R1_POSTERIOR)
    overrides["Np"] = ("N", 100.0, 100000.0, "LU")   # transient pool, S6 only
    overrides["rb"] = ("A", 0.05, 0.95, "UN")        # Spain share of the pool
    return scs, conditions, overrides


# Posterior of R2 scenario 1 (Australia from Italy alone), from which R3
# inherits its Australian arm. abcranger --chosenscen 1 --noob 2000 over the
# 150k reference table, job 297690 on Mulatona. Median [90% CI], and the CI
# width as a FRACTION OF THE PRIOR WIDTH on the prior's own scale -- log for
# LU, linear for UN -- which is the criterion that decides what may be
# narrowed:
#
#   N3 Italy  65235 [ 23968,  97631]   20%  <- identified
#   N1 Spain  19572 [  5129,  61823]   36%  <- identified
#   Nb        706   [   114,   1731]   39%  <- identified (founder size)
#   N2 France 24542 [  4834,  86498]   42%  <- identified
#   rs        0.850 [ 0.494,  0.958]   66%  <- identified, marginally
#   tm2       5592  [  1620,  19117]   78%
#   N4 Aus    23914 [   310,  92734]   83%
#   ti        85    [    49,    142]   88%
#   tm1       1211  [   562,   2323]   91%
#   tb        29    [     3,     48]   92%
#
# NOT "NMAE < 1". ti has NMAE 0.25 and is plainly unidentified: its interval
# covers 88% of a prior that was already narrow. Only the first five carry
# forward. The three native Ne's became identifiable here and were NOT in R1
# -- adding Australia's 38 individuals and 8534 loci is what pinned them.
R2_POSTERIOR = {
    "N1":  ("N", 5128.8, 61822.7, "LU"),
    "N2":  ("N", 4834.0, 86497.7, "LU"),
    "N3":  ("N", 23967.5, 97630.8, "LU"),
    "NbA": ("N", 114.0, 1731.0, "LU"),      # R2 called it Nb; R3 splits A / U
    "rs":  ("A", 0.4939, 0.9584, "UN"),
}


def build_R3(d, win):
    """R3 - source of the North American invasion. Eight candidate sources.

    Spain=1 France=2 Italy=3 Australia=4 USA=5 ghost=6 pool=7 (6, 7 unsampled).

      U1  Italy alone          U5  Italy + Spain
      U2  Spain alone          U6  Italy + ghost
      U3  ghost alone          U7  Spain + ghost
      U4  Australia alone      U8  Italy + Spain + ghost

    The three native/ghost candidates with every pairwise and the three-way
    mixture, plus Australia as a secondary introduction. AUSTRALIA APPEARS ONLY
    AS A PURE SOURCE: a consignment that was simultaneously Australian and
    European is not a history anyone proposes, and spending scenarios on it
    would blur the one contrast (U4) that the round exists to settle.

    ITALY IS *NOT* FORCED INTO EVERY MIXTURE, unlike R2. There the asymmetry was
    earned -- Nei Italy-Australia 0.0039 against Spain-Australia 0.0393. North
    America has no such anchor: it is the population that sits apart from every
    sampled native one, so the unsampled source is the leading hypothesis rather
    than a control, and Spain+ghost has to be allowed to compete without Italy.

    AUSTRALIA'S OWN HISTORY IS FIXED to R2's answer -- founded from Italy alone
    at tiA, through a bottleneck NbA whose prior is R2's posterior. Every
    scenario carries the same Australian arm and the same North American
    founder bottleneck (tbU, NbU), so the contrast is purely one of source.
    """
    top = win["R1"]
    aus = win["R2"]
    root = _root_pop(top)

    # R2's numbering, which this mapping is written against:
    #   1 Italy | 2 Spain | 3 ghost | 4 Italy+Spain | 5 Italy+ghost | 6 triple
    # Anything other than 1 means Australia is NOT a simple Italian daughter and
    # the arm below is wrong -- an extra source would have to be carried into
    # every one of the eight scenarios, with its own Ne and divergence time.
    if aus != 1:
        raise SystemExit(
            "abc_build: R3 is written for R2 winner 1 (Australia from Italy "
            "alone) and got %r. Australia's arm has to be rebuilt for that "
            "winner before R3 means anything -- see notes_wp3_abc_state.md "
            "section 6.6." % aus)

    scs = []

    def base(ne):
        """Everything the eight scenarios share: the samples, both founder
        bottlenecks, and Australia's Italian origin."""
        s = Scenario(ne)
        for p in (1, 2, 3, 4, 5):
            s.sample(p)
        s.varne("tbU", 5, "NbU")     # North American founding bottleneck
        s.varne("tbA", 4, "NbA")     # Australian founding bottleneck (from R2)
        return s

    def close(s, ghost):
        """Australia's arm, the native backbone, and the ghost's divergence.
        Written after the USA event so the body stays in chronological order."""
        s.merge("tiA", 3, 4)                       # Australia <- Italy (R2)
        native_topology(s, "tm1", "tm2", top)
        if ghost:
            s.merge("tg", root, 6)
        return s

    ne_n = ["N1", "N2", "N3", "N4", "N5"]
    ne_g = ne_n + ["Ng"]
    ne_p = ne_g + ["Np"]

    # -- single-source -------------------------------------------------------
    s1 = base(ne_n); s1.merge("tiU", 3, 5); close(s1, False); scs.append(s1)  # Italy
    s2 = base(ne_n); s2.merge("tiU", 1, 5); close(s2, False); scs.append(s2)  # Spain
    s3 = base(ne_g); s3.merge("tiU", 6, 5); close(s3, True);  scs.append(s3)  # ghost
    # Australia. tiA>tiU IS LOAD-BEARING here and not tidiness: this scenario
    # merges North America INTO Australia at tiU and then dissolves Australia at
    # tiA, so a draw with tiU > tiA asks lineages to enter a population that no
    # longer exists. DIYABC does not complain -- it simulates every dataset,
    # reports the right locus counts, and writes a 44-BYTE header-only reference
    # table. That was the whole R3 failure of the first corrida.
    s4 = base(ne_n); s4.merge("tiU", 4, 5); close(s4, False); scs.append(s4)

    # -- two-source mixtures --------------------------------------------------
    s5 = base(ne_n); s5.split("tiU", 5, 3, 1, "ru"); close(s5, False); scs.append(s5)
    s6 = base(ne_g); s6.split("tiU", 5, 3, 6, "ru"); close(s6, True);  scs.append(s6)
    s7 = base(ne_g); s7.split("tiU", 5, 1, 6, "ru"); close(s7, True);  scs.append(s7)

    # -- three-source mixture -------------------------------------------------
    # Same transient-pool construction as R2 scenario 6: `split` dissolves the
    # derived population looking backwards, so serial pulses cannot be stacked
    # onto one index. Pop 7 exists only between tiU and tiU2.
    s8 = base(ne_p)
    s8.split("tiU", 5, 3, 7, "ru")      # USA  = ru*Italy + (1-ru)*pool
    s8.split("tiU2", 7, 1, 6, "rb")     # pool = rb*Spain + (1-rb)*ghost
    close(s8, True)
    scs.append(s8)

    # CONDITION COVERAGE, checked at build time by condition_coverage():
    #   tiU>tbU  tiA>tbA  tiA>tiU  tm1>tiA  tm2>tm1   all eight
    #   tg>tm2   tg>tiU                               U3,U6,U7,U8 (the ghosts)
    #   tiU2>tiU  tg>tiU2                             U8 only
    # tg>tiU is redundant given tg>tm2>tm1>tiA>tiU, and stated anyway: the chain
    # that "obviously" reached everything is exactly what silently failed to
    # reach R4a's star topologies. Redundant conditions cost nothing.
    conditions = ["tiU>tbU", "tiA>tbA", "tiA>tiU", "tm1>tiA", "tm2>tm1",
                  "tg>tm2", "tg>tiU", "tiU2>tiU", "tg>tiU2"]

    overrides = dict(R2_POSTERIOR)
    overrides["Np"] = ("N", 100.0, 100000.0, "LU")
    overrides["rb"] = ("A", 0.05, 0.95, "UN")
    # Time the North American consignment was pooled, held above tiU. Same
    # window as tiU itself: a pool assembled for shipping is contemporaneous
    # with the shipping, not an ancient population.
    overrides["tiU2"] = ("T", 40.0, 145.0, "UN")
    # tm1/tm2 keep the R1 posterior R2 also used: R2 did not sharpen them
    # (91% and 78% of their already-narrowed widths), so there is nothing new
    # to impose, but reverting them to the original decade-wide boxes would
    # throw away what R1 did establish.
    overrides["tm1"] = ("T", 517.0, 2449.0, "LU")
    overrides["tm2"] = ("T", 1252.0, 29375.0, "LU")
    return scs, conditions, overrides


# Posterior of R3 scenario 4 (USA a secondary introduction FROM Australia --
# "tiU merge 4 5" in the event grammar, not a direct European source). Median
# [90% CI] from abcranger --chosenscen 4 --noob 2000 --ntree 1000 over the
# 160k-record reference table, job 297821 on Mulatona. CI width as a FRACTION
# OF THE PRIOR WIDTH on the prior's own scale (log for LU, linear for UN),
# same criterion as R1_POSTERIOR/R2_POSTERIOR:
#
#   tm2  9546  [ 5536,  16157]   34%  <- identified
#   NbU   603  [    68,   1700]   47%  <- identified
#   tiU    52  [    41,     84]   41%  <- identified (the finding itself)
#   tm1  2006  [  1158,   2379]   46%  <- identified
#   rs   0.825 [ 0.720,  0.935]   46%  <- identified
#   N1   6678  [  5225,  14016]   40%  <- identified
#   N4  45733  [  2902,  91211]   50%  <- identified
#   NbA   859  [   311,   1564]   59%  <- identified
#   N3  72455  [ 36777,  95472]   68%  <- borderline, kept
#   tiA   112  [    64,    146]   78%  <- NOT identified
#   N5  53415  [   517,  98501]   76%  <- NOT identified
#   N2  18669  [  5822,  75985]   89%  <- NOT identified
#
# NOT YET CONSUMED by any builder: the R4/R5 redesign (2026-09-02, see
# admin_docs/notes_wp3_abc_state.md section 6.6.6) has R4 resolve Australia's
# OWN per-deme sources first and only then inject the USA arm, so it inherits
# from R2's per-deme results, not from this round's single aggregate Ne's.
# Kept here anyway, for the record and because tiU is the number the "USA
# from Australia" finding rests on -- and because the wide-prior check (job
# 297695) came back at 30.3% outside the 95% interval, the SAME HWm/HBm/NEIm-
# fail-while-FST1-flips-to-1.0 pattern R1 and R2 both showed from narrowing
# several Ne's jointly (sections 6.4, 6.5.2). Confirm here the same way: the
# LDA joint-space check (abc_lda_dump.sh + abc_lda_plot.R), not by
# re-reading the marginal prior_check.log in isolation.
R3_POSTERIOR = {
    "N1":  ("N", 5224.59, 14016.2, "LU"),
    "N3":  ("N", 36777.0, 95472.3, "LU"),
    "N4":  ("N", 2902.0, 91210.6, "LU"),
    "NbA": ("N", 311.0, 1564.0, "LU"),
    "NbU": ("N", 68.4361, 1700.0, "LU"),
    "tiU": ("T", 41.0, 84.0, "UN"),
    "tm1": ("T", 1158.0, 2379.0, "LU"),
    "tm2": ("T", 5535.83, 16156.8, "LU"),
    "rs":  ("A", 0.71955, 0.93459, "UN"),
}


# DIYABC evaluates a condition only for the scenarios that declare EVERY
# parameter it names; one that mentions a parameter the scenario does not use is
# silently skipped. So a CHAIN of conditions constrains a parameter only in the
# scenarios that happen to carry the whole chain.
#
# That cost us job 407707. R4a shipped with ts1>tb, ts2>ts1, ti>ts2, which pins
# tb below ts2 only THROUGH ts1 -- and the star topologies (S1/S4/S5) and the
# independent one (S2) never declare ts1. In those scenarios tb was left free,
# and 24.2% of their records (285 of 1178) were drawn with ts2 < tb: the founder
# varNe fired on demes that a merge had already dissolved. The two chain
# scenarios, S3 and S6, do declare ts1 and had 0 violations in 795 records --
# which is how the bug stayed invisible in the topologies anyone looked at.
#
# ts2>tb and ti>tb are redundant wherever the chain already applies, so they
# leave the accepted region of S3/S6 untouched. They exist to reach the
# scenarios the chain cannot: ts2>tb covers the stars, ti>tb covers S2, which
# names no split time at all.
#
# The invariant this encodes: tb is the most recent event in every scenario, so
# the founder bottleneck always precedes the split it belongs to. Keep any new
# time parameter constrained DIRECTLY against tb, never only through another.
T_ORDER_CONDITIONS = ["ts1>tb", "ts2>ts1", "ti>ts2", "ts2>tb", "ti>tb"]


# R4a IS RETIRED (2026-09-07). It asked purely about relationships among the
# three Australian demes with no external source -- which stayed a decent
# question but got superseded before it was ever run standalone: R3 confirmed
# "USA descends from Australia" (section 6.6.4), which raised the sharper
# question of where EACH Australian deme's founders came from (build_R4
# below), and that design already includes "founded by translocation from
# another Australian deme" as one of its candidate sources -- exactly the
# within-Australia relationship build_R4a existed to test, just asked
# alongside the external-source question rather than on its own. Kept here,
# like build_R1b, as the record of what was tried; no stage named R4a exists
# in design.json any more, so it is never invoked.
def build_R4a(d, win):
    """R4a - where the Australian introduction landed, and how it spread.

    Italy=1 Australia_West=2 Australia_East=3 Australia_Canberra=4.

    Two families of topology, plus the null of independent introductions:

      star(root)         one introduction into `root`, then a simultaneous
                         radiation to the other two metapopulations
      chain(root>mid>tip) one introduction into `root`, then serial
                         translocation root -> mid -> tip

      S1  star from East                       S4  star from Canberra
      S2  three independent introductions      S5  star from West
      S3  chain East -> Canberra -> West       S6  chain West -> Canberra -> East

    S1-S3 keep their numbering from the 2026-08-20 rebuild so results stay
    comparable across runs; S4-S6 were added the same day at Lican's request.
    Note that "East -> Canberra -> West" was already S3, so the four topologies
    asked for came to three new scenarios, not four.

    The set is NOT exhaustive: with three demes there are 3 stars and 6 chains.
    The three chains not represented are West->East->Canberra,
    East->West->Canberra and the two rooted at Canberra. Adding them costs
    reference-table depth per scenario, which is the trade-off to weigh if the
    out-of-bag error comes back high.

    WHAT WAS WRONG BEFORE (job 406631, fixed 2026-08-20). S1 and S3 carried the
    IDENTICAL topology -- both did `merge ts1 3 4` then `merge ts2 3 2`. The
    only difference was that S3 applied the East's bottleneck at `ti` instead of
    `tb`; and because S3's `ti varNe 3 Nb3` was immediately followed by
    `ti merge 1 3`, that resize lasted zero generations and had no coalescent
    effect whatsoever. The two scenarios were therefore very nearly the same
    model, which is why R4a came back a near-tie (raw votes 0.444 / 0.396) with
    abcranger's calibrated row flipping to scenario 2. The docstring described a
    serial spread that the code never implemented.

    Every scenario now shares one bottleneck structure, so the model choice
    contrasts TOPOLOGY and nothing else.
    """
    scs = []
    # Nd* rather than N*: the invaded-range demes get their own, much narrower
    # size prior. See params$abc_priors in config.R.
    ne = ["N1", "Nd2", "Nd3", "Nd4"]

    def founded(sc):
        """Founder bottleneck: each deme sits at Nb from tb back to its split.

        The resize must be at `tb`, NOT at the split time. DIYABC reads events
        backwards in time, so a varNe placed at the same generation as the merge
        that dissolves the population lasts zero generations and does nothing.
        The bottleneck only bites over the interval tb..t_split.
        """
        return sc.varne("tb", 2, "Nb2").varne("tb", 3, "Nb3").varne("tb", 4, "Nb4")

    def new():
        sc = Scenario(ne)
        for pop in (1, 2, 3, 4):
            sc.sample(pop)
        return founded(sc)

    def star(root, leaves):
        """One introduction into `root`, both other demes budding off together."""
        sc = new()
        for leaf in leaves:
            sc.merge("ts2", root, leaf)
        sc.merge("ti", 1, root)
        return sc

    def chain(root, mid, tip):
        """Serial translocation root -> mid -> tip. The TIP split is the most
        recent, so it takes ts1; the mid split takes ts2 (ts2 > ts1)."""
        sc = new()
        sc.merge("ts1", mid, tip)
        sc.merge("ts2", root, mid)
        sc.merge("ti", 1, root)
        return sc

    def independent():
        sc = new()
        sc.merge("ti", 1, 2).merge("ti", 1, 3).merge("ti", 1, 4)
        return sc

    WEST, EAST, CANBERRA = 2, 3, 4

    scs.append(star(EAST, [WEST, CANBERRA]))          # S1
    scs.append(independent())                          # S2
    scs.append(chain(EAST, CANBERRA, WEST))            # S3
    scs.append(star(CANBERRA, [EAST, WEST]))           # S4
    scs.append(star(WEST, [EAST, CANBERRA]))           # S5
    scs.append(chain(WEST, CANBERRA, EAST))            # S6

    return scs, list(T_ORDER_CONDITIONS)


# Population indices fixed by R4w/R4e/R4c.snp (identical in all three, see
# abc_design.R): Italy=1 Spain=2 West=3 East=4 Canberra=5, ghost=6, pool=7.
# `SUF` preserves the Nd2/Nd3/Nd4, Nb2/Nb3/Nb4 naming build_R4a already
# established for West/East/Canberra respectively, so the invaded-range-size
# and founder-bottleneck-size priors need no new entries in config.R.
_R4_DEMES = {"W": 3, "E": 4, "C": 5}
_R4_SUF = {3: "2", 4: "3", 5: "4"}


def build_R4(d, focal):
    """R4<w/e/c> - where did THIS Australian metapopulation's founders come
    from. One call per deme (`focal` in "W","E","C" -- see build_R4w/e/c
    below). Replaces build_R4a (see the retirement note above); design
    decided 2026-09-07, notes_wp3_abc_state.md section 6.6.6.

    Italy=1 Spain=2 West=3 East=4 Canberra=5, ghost=6, pool=7 (6,7 unsampled).
    Fixed regardless of which deme is `focal`.

    NON-FOCAL DEMES ARE HELD FIXED, FOUNDED FROM ITALY ALONE. Asked explicitly
    (2026-09-07) rather than decided silently, because it is a modelling
    assumption and not a mechanical choice: testing all three demes' sources
    jointly is the cartesian-product trap already flagged for build_R4a
    (source x source x source, tens of scenarios, no vote attributable to any
    one thing -- the same lesson build_R4a taught about combining source and
    topology in one round). Holding the other two at "founded from Italy" --
    R2's own answer for Australia as one aggregate, posterior 0.876 -- keeps
    each sub-round to ONE question, at the cost of asserting rather than
    testing the other two demes' own history. If a later check finds a
    non-focal deme's own source is not simply Italian, the sub-round(s) that
    held it fixed need re-running with the corrected fixed history.

    Both non-focal demes share their OWN founding time `tiO` (one parameter,
    not two) -- they are nuisance history here, not the question this round
    asks, and forcing a single shared time costs nothing the round is trying
    to measure while keeping the parameter count down.

    Eight scenarios for the FOCAL deme, mirroring build_R2's six single/mixed
    native sources plus two translocation candidates that were not askable as
    an external-source question before:
      S1 Italy alone             S5 Italy + ghost
      S2 Spain alone             S6 Italy + Spain + ghost (triple)
      S3 ghost alone             S7 translocation from the first other deme
      S4 Italy + Spain           S8 translocation from the second other deme

    TRANSLOCATION ORDERING. S7/S8 found the focal deme from an ALREADY
    established sister deme (a human-mediated transfer after the original
    invasion), not from a native source directly. Backwards in time the focal
    deme's own bottleneck (`tb`) precedes its merge into the sister (`tt`,
    forced newer than `tb`), and the sister's own merge into Italy (`tiO`)
    has to be OLDER than that transfer -- `tiO>tt` -- or DIYABC is asked to
    found the focal deme from a population that had already coalesced into
    Italy, the same "merge into a population that no longer exists" failure
    mode documented for R3/R4a (see validate_event_order).
    """
    if focal not in _R4_DEMES:
        raise SystemExit("abc_build: build_R4 focal must be W/E/C, got %r" % focal)
    fidx = _R4_DEMES[focal]
    others = [_R4_DEMES[x] for x in ("W", "E", "C") if x != focal]

    def sister_history(sc):
        """Both non-focal demes: shared bottleneck time, own bottleneck size,
        straight to Italy at the shared `tiO`. Identical across all eight
        scenarios, so the contrast stays purely about the focal deme.

        Also closes Spain into Italy at `tm` -- UNCONDITIONALLY, in every one
        of the eight scenarios, not just the ones where Spain is one of the
        focal deme's candidate sources. R4a.snp has no France, so there is no
        native-topology chain (as R1/R2/R3 have) to already collapse Italy and
        Spain into one ancestral population; without this merge DIYABC refuses
        every scenario outright ("more than one population (1,2) are
        ancestral"), which is a HARNESS error caught immediately at
        readheaders(), not a hang -- discovered running the size probe for
        this round, 2026-09-08."""
        for o in others:
            sc.varne("tb", o, "Nb" + _R4_SUF[o])
        for o in others:
            sc.merge("tiO", 1, o)
        sc.merge("tm", 1, 2)
        return sc

    def new(ne):
        sc = Scenario(ne)
        for p in (1, 2, 3, 4, 5):
            sc.sample(p)
        sc.varne("tb", fidx, "Nb" + _R4_SUF[fidx])
        return sc

    ne_n = ["N1", "N2", "Nd2", "Nd3", "Nd4"]
    ne_g = ne_n + ["Ng"]
    ne_p = ne_g + ["Np"]

    scs = []
    s1 = new(ne_n); s1.merge("ti", 1, fidx); sister_history(s1); scs.append(s1)   # Italy
    s2 = new(ne_n); s2.merge("ti", 2, fidx); sister_history(s2); scs.append(s2)   # Spain
    s3 = new(ne_g)                                                                # ghost
    s3.merge("ti", 6, fidx); s3.merge("tg", 1, 6); sister_history(s3); scs.append(s3)
    s4 = new(ne_n); s4.split("ti", fidx, 1, 2, "ra"); sister_history(s4); scs.append(s4)  # Italy+Spain
    s5 = new(ne_g)                                                                # Italy+ghost
    s5.split("ti", fidx, 1, 6, "ra"); s5.merge("tg", 1, 6); sister_history(s5); scs.append(s5)
    s6 = new(ne_p)                                                                # triple
    s6.split("ti", fidx, 1, 7, "ra")
    s6.split("ti2", 7, 2, 6, "rb")
    s6.merge("tg", 1, 6)
    sister_history(s6)
    scs.append(s6)
    o1, o2 = others
    s7 = new(ne_n); s7.merge("tt", o1, fidx); sister_history(s7); scs.append(s7)  # translocation from o1
    s8 = new(ne_n); s8.merge("tt", o2, fidx); sister_history(s8); scs.append(s8)  # translocation from o2

    conditions = ["ti>tb", "ti2>ti", "tg>ti", "tg>ti2", "tiO>tb", "tt>tb", "tiO>tt",
                  # Spain (population 2) is a live, separate population until
                  # `tm`; in S2/S4/S6 it is also one of the focal deme's
                  # sources, so it must still exist -- not yet merged into
                  # Italy -- at whichever time draws on it (ti for S2/S4, ti2
                  # for S6's pool split). Both stated DIRECTLY, not chained
                  # through ti2>ti, per the condition-coverage lesson.
                  "tm>ti", "tm>ti2"]
    return scs, conditions


def build_R4w(d):
    return build_R4(d, "W")


def build_R4e(d):
    return build_R4(d, "E")


def build_R4c(d):
    return build_R4(d, "C")


# R4j: Italy=1 West=2 East=3 Canberra=4, fixed by R4j.snp (abc_design.R).
# Deme suffixes 2/3/4 keep Nd2/Nd3/Nd4, Nb2/Nb3/Nb4 and tb2/tb3/tb4 aligned
# with the population index, so a parameter name says which deme it belongs to
# without a lookup. Letters W/E/C name the same demes inside the edge-time
# parameters (see build_R4j).
_R4J_IDX = {"W": 2, "E": 3, "C": 4}
_R4J_DEMES = ("W", "E", "C")


def _r4j_topologies():
    """Every rooted topology on Italy + the three demes, enumerated.

    A topology is a parent map: each deme's founder is Italy ("I") or another
    deme. Valid iff no deme is its own ancestor, i.e. every chain of parents
    terminates at Italy. By Cayley there are exactly 4^(4-2) = 16 labelled
    trees on four vertices rooted at a fixed one, and this returns all of them
    (6 chains, 3 hubs, 1 star, 6 "two from Italy plus one off a deme").

    Enumerated rather than typed out so the menu is provably the COMPLETE
    space and not a hand-picked subset -- which is the whole point of the
    round: nobody can object that only the expected histories were tested.
    Order is fixed and deterministic so scenario numbers are stable across
    rebuilds (a header that renumbers its scenarios between runs would
    invalidate every stored winner).
    """
    import itertools
    out = []
    for parents in itertools.product(("I",) + _R4J_DEMES, repeat=3):
        p = dict(zip(_R4J_DEMES, parents))
        ok = True
        for d in _R4J_DEMES:
            seen, cur = set(), d
            while cur != "I":
                if cur in seen:          # cycle: d is its own ancestor
                    ok = False
                    break
                seen.add(cur)
                cur = p[cur]
            if not ok:
                break
        if ok:
            out.append(p)
    return out


def _r4j_edge(parent, child):
    """Name of the time parameter for the edge parent -> child."""
    return "t%s%s" % ("i" if parent == "I" else parent, child)


def _r4j_all_edges():
    return [(p, c) for c in _R4J_DEMES for p in ("I",) + _R4J_DEMES if p != c]


def build_R4j(d):
    """R4j - the three Australian demes and Italy in ONE model: which joint
    topology relates them, and (by parameter estimation afterwards) when each
    entered and how its Ne changed. Designed 2026-09-14,
    notes_wp3_abc_state.md section 6.6.7.

    Italy=1 West=2 East=3 Canberra=4. No Spain, no ghost.

    WHY THIS ROUND. R4w/R4e/R4c each answered for ONE deme while freezing the
    other two as "founded from Italy" -- an assumption those same sub-rounds
    falsify for West and Canberra, so all three ran on a misspecified
    background. It is visible in the adequacy gate: of the 14 statistics R4w's
    winner fails, the only among-deme ones are the pairs involving CANBERRA
    (FST2m/v_3.5 and _4.5), whose history R4w had frozen wrong, while
    FST2m_3.4 -- the West-East pair its own translocation connects -- passes.
    Putting the three demes in one model removes the misspecification.

    WHY NO SPAIN AND NO GHOST. The external source is settled and this round
    does not re-ask it. R2 asked it with Australia aggregated (Italy alone /
    Spain alone / ghost alone / the three mixtures) and answered ITALY ALONE,
    posterior 0.876, with the ghost scenarios rejected. R4 then asked it again
    per deme with the same six source options plus two translocations, and
    Italy or a translocation won in all three sub-rounds -- Spain and the
    ghost lost every time. Dropping Spain also removes 8 of the 14 statistics
    R4w's winner failed: it enters R4 as an n=10 leaf with no structure of its
    own, and most of the residual misfit was its.

    THE MENU IS THE COMPLETE SPACE, NOT A SELECTION. With pure merges (no
    admixture -- decided with the user) and three demes ultimately from Italy,
    the possible histories are the trees on four labelled vertices rooted at
    Italy: exactly 16 by Cayley. All 16 are emitted, enumerated by
    _r4j_topologies rather than written out.

    TIMES ARE NAMED BY EDGE, AND THAT IS THE LOAD-BEARING CHOICE.
    A DIYABC condition block is GLOBAL to every scenario in the header, so an
    ordering cannot be applied only where it holds. Two tempting schemes both
    fail:

      - By deme (tfW/tfE/tfC): the condition that makes a chain coherent,
        "East must still exist to found West", is TRUE in the chain and FALSE
        in the star, and there is no way to scope it.
      - By RANK (ti > ts2 > ts1, demes assigned to ranks): correct wherever
        the topology forces an order, but in the STAR it invents one -- it
        would force "East entered first, Canberra last" when three
        independent introductions have no order at all. The star is the null
        hypothesis the whole translocation claim is tested against, so
        crippling it is the one thing not to do. (R4j v1 shipped this way and
        was cancelled for it, job 298975.)

    Naming the time after the EDGE solves it. There are 9 possible edges and
    each topology uses 3. The only structural requirement is that a parent
    exist when its child buds off, i.e. t(X->Y) > t(Y->Z); declaring that for
    every chainable PAIR of edges means it is evaluated exactly in the
    scenarios that declare both -- which are precisely those where Y is X's
    child and Z's parent, where the ordering is always right. Between two
    independent introductions from Italy (tiW vs tiE) NO condition is
    declared, so the star is free. 9 edge times + 3 tb + 4 Ne = 16 parameters,
    against 48 time parameters for per-topology naming.

    Expect many conditions to report "(partial)" for this stage. Here that is
    correct and deliberate -- it is the mechanism scoping each condition to
    where it applies -- not the silent-drop hazard of a chained constraint.
    What must never happen is a condition reaching ZERO scenarios, and
    condition_coverage already refuses to write the header in that case.
    """
    scs = []
    for parents in _r4j_topologies():
        sc = Scenario(["N1", "Nd2", "Nd3", "Nd4"])
        for p in (1, 2, 3, 4):
            sc.sample(p)
        # Each deme's founder bottleneck: size Nb_d from tb_d back to its own
        # entry, Nd_d from tb_d to the present. Identical in all 16, so the
        # contrast between scenarios is purely topological. Listed first, while
        # every deme is still alive.
        for dm in _R4J_DEMES:
            i = _R4J_IDX[dm]
            sc.varne("tb%d" % i, i, "Nb%d" % i)

        # DIYABC applies events IN FILE ORDER, not in order of their time
        # parameters, and every population an event names has to still exist at
        # that point in the listing. So emit deepest-first: a deme is absorbed
        # only after everything that descends from it already has. (Emitting
        # oldest-first is what killed job 298960 with "more than one population
        # are ancestral".)
        def depth(dm):
            n, cur = 0, dm
            while cur != "I":
                n += 1
                cur = parents[cur]
            return n

        for dm in sorted(_R4J_DEMES, key=depth, reverse=True):
            par = parents[dm]
            into = 1 if par == "I" else _R4J_IDX[par]
            sc.merge(_r4j_edge(par, dm), into, _R4J_IDX[dm])
        scs.append(sc)

    conditions = []
    edges = _r4j_all_edges()
    # (1) A parent must outlive the budding of its child: for every pair of
    # edges X->Y and Y->Z, the edge that created Y is older than the edge by
    # which Y creates Z. Evaluated only where both edges exist, which is
    # exactly where the ordering holds.
    for (x, y) in edges:
        for (y2, z) in edges:
            if y2 == y and z != x:
                conditions.append("%s>%s" % (_r4j_edge(x, y), _r4j_edge(y, z)))
    # (2) Each deme's bottleneck precedes its own entry, stated DIRECTLY
    # against every edge that could be its entry -- never chained through
    # another time, which is the failure that cost job 407707.
    for dm in _R4J_DEMES:
        for (p, c) in edges:
            if c == dm:
                conditions.append("%s>tb%d" % (_r4j_edge(p, c), _R4J_IDX[dm]))
    return scs, conditions


# R4.1: Italy=1 Spain=2 West=3 East=4 Canberra=5, fixed by R4.1.snp, which is
# the same population set R4w/R4e/R4c use. The deme suffixes stay 2/3/4 so
# Nd2/Nd3/Nd4, Nb2/Nb3/Nb4 and tb2/tb3/tb4 keep meaning West/East/Canberra, as
# they do in build_R4 and build_R4j; only the population INDEX shifts by one to
# make room for Spain.
_R41_IDX = {"W": 3, "E": 4, "C": 5}
_R41_SUF = {3: "2", 4: "3", 5: "4"}


def build_R41(d):
    """R4.1 - the canonical R4: which joint topology relates the three
    Australian demes, with Italy as the sole source. Supersedes build_R4j
    (2026-09-15), notes_wp3_abc_state.md section 6.6.7.

    Italy=1 Spain=2 West=3 East=4 Canberra=5. No ghost.

    THE MENU IS IDENTICAL TO build_R4j'S: the complete space of 16 rooted
    topologies, enumerated by _r4j_topologies, with times named by EDGE. That
    machinery is unchanged and its reasoning is documented there -- read that
    docstring first; this one only records what differs and why.

    WHAT DIFFERS: SPAIN IS BACK IN THE DATA, AND ONLY IN THE DATA.
    build_R4j dropped Spain on the argument that it was a chronic source of
    adequacy failures (8 of the 14 statistics R4w's winner failed involved it,
    as an n=10 leaf with no structure of its own). That prediction was wrong,
    and the round measured how wrong: the gate went from 13.1% to 29.7%, and
    the failures moved to ITALY -- HWm_1, HWv_1 and every statistic touching
    them -- while the three demes kept fitting their own diversity fine.

    An Ne prior cannot fix that, which was checked rather than assumed:

      - R1 and R2 already draw Italy's size from the same LU[100,100000] box,
        so there is no different prior to import, and no round has ever run
        parameter estimation, so there is no posterior to import either.
      - In R4j's own reference table, simulated HWm_1 runs 0.1026-0.2567
        (median 0.2282) against an observed 0.1201. Reaching the observed
        needs N1 around 100-160 -- the floor of the prior -- i.e. an effective
        size of ~100 diploids for the Italian native range.
      - HWv_1 is worse and decisive: simulated 0.0240-0.0311 across every
        draw, observed 0.0133, outside the range always AND flat in N1. No
        prior on Ne moves it.

    What does fit is the five-population configuration: in R4w, on the same
    8396-locus subset, HWm_1 gives p=0.44 and HWv_1 p=0.25. Italy's OBSERVED
    diversity is stable across subsets (HWv_1 is 0.0122-0.0135 in all five
    rounds); what moves is the simulated distribution. So Spain returns as a
    sampled population that merges into Italy at `tm` and nothing else --
    identical in all 16 scenarios, carrying no contrast. The menu stays
    Italy-only: the external source is settled (R2, Italy alone, posterior
    0.876, ghost voted 0.000) and this round does not re-ask it.

    `merge("tm", 1, 2)` is also what keeps DIYABC from refusing the header
    outright. R4.1.snp has no France, so there is no native-topology chain to
    collapse Italy and Spain into one ancestral population, and without this
    merge every scenario fails readheaders() with "more than one population
    (1,2) are ancestral" -- a harness error, not a hang (job 298041).

    SCENARIO NUMBERING IS PRESERVED. _r4j_topologies enumerates from the
    parent map, which knows nothing about population indices, so scenario k
    here is the same topology as scenario k in R4j. That is what lets the
    conditional sub-rounds of R4.2/R4.3 be expressed as --groups over this
    table (see abc_groups_R4.sh) instead of as rounds of their own.
    """
    scs = []
    for parents in _r4j_topologies():
        sc = Scenario(["N1", "N2", "Nd2", "Nd3", "Nd4"])
        for p in (1, 2, 3, 4, 5):
            sc.sample(p)
        for dm in _R4J_DEMES:
            i = _R41_IDX[dm]
            sc.varne("tb" + _R41_SUF[i], i, "Nb" + _R41_SUF[i])

        # Deepest-first, for the file-order reason spelled out in build_R4j.
        def depth(dm):
            n, cur = 0, dm
            while cur != "I":
                n += 1
                cur = parents[cur]
            return n

        for dm in sorted(_R4J_DEMES, key=depth, reverse=True):
            par = parents[dm]
            into = 1 if par == "I" else _R41_IDX[par]
            sc.merge(_r4j_edge(par, dm), into, _R41_IDX[dm])
        # Spain last: it is never a parent or a child of any deme, so it stays
        # alive through every event above, and closing it into Italy here is
        # what makes each scenario terminate in ONE ancestral population.
        sc.merge("tm", 1, 2)
        scs.append(sc)

    conditions = []
    edges = _r4j_all_edges()
    for (x, y) in edges:
        for (y2, z) in edges:
            if y2 == y and z != x:
                conditions.append("%s>%s" % (_r4j_edge(x, y), _r4j_edge(y, z)))
    for dm in _R4J_DEMES:
        for (p, c) in edges:
            if c == dm:
                conditions.append("%s>tb%s" % (_r4j_edge(p, c),
                                               _R41_SUF[_R41_IDX[dm]]))
    # Spain's divergence predates the whole Australian history. Stated against
    # the three edges FROM Italy and not against the intra-Australian ones,
    # because those are already below an Italy edge through family (1) above
    # and every scenario declares at least one Italy edge -- so this is
    # complete, not a chain. Redundant given the priors (tm is LU[500,250000],
    # the invasion edges UN[45,150]); declared anyway, because the lesson of
    # job 407707 is that an ordering you rely on gets written down.
    for dm in _R4J_DEMES:
        conditions.append("tm>%s" % _r4j_edge("I", dm))
    return scs, conditions


def build_R4b(d, win):
    """R4b - number of introductions WITHIN North America.

    Italy=1 USA_Florida=2 USA_east=3 USA_midWest=4.
    S1 single Florida introduction + serial expansion FL -> east -> midWest
    S2 three independent introductions
    S3 single Florida introduction, then east and midWest independently from
       Florida (star)

    Unlike R4a, these three topologies were already genuinely distinct. What
    changed on 2026-08-20 is that the bottleneck structure is now identical
    across the three, so the contrast is purely topological, and the separate
    `ti2` is gone: the founder bottleneck takes its duration from the tb..ti
    interval, which is what `ti2` was awkwardly providing for Florida alone.
    """
    scs = []
    ne = ["N1", "Nd2", "Nd3", "Nd4"]

    def founded(sc):
        # See the note in build_R4a: the resize has to precede the split by a
        # real number of generations or it is a no-op.
        return sc.varne("tb", 2, "Nb2").varne("tb", 3, "Nb3").varne("tb", 4, "Nb4")

    s1 = Scenario(ne)
    for p in (1, 2, 3, 4):
        s1.sample(p)
    founded(s1)
    s1.merge("ts1", 3, 4).merge("ts2", 2, 3).merge("ti", 1, 2)
    scs.append(s1)

    s2 = Scenario(ne)
    for p in (1, 2, 3, 4):
        s2.sample(p)
    founded(s2)
    s2.merge("ti", 1, 2).merge("ti", 1, 3).merge("ti", 1, 4)
    scs.append(s2)

    s3 = Scenario(ne)
    for p in (1, 2, 3, 4):
        s3.sample(p)
    founded(s3)
    s3.merge("ts2", 2, 3).merge("ts2", 2, 4).merge("ti", 1, 2)
    scs.append(s3)

    return scs, list(T_ORDER_CONDITIONS)


def build_R5(d):
    """R5 - what happened INSIDE North America, given that it came from Australia.

    Australia=1 USA_Florida=2 USA_east=3 USA_midWest=4. All four sampled; no
    ghost, no pool.

      S1  two introductions, contact in the middle: Florida and midWest founded
          separately from Australia, and east FORMED BY ADMIXTURE of the two
          fronts when they met
      S2  one introduction at Florida, then Florida -> east -> midWest
      S3  one introduction at midWest, then midWest -> east -> Florida

    So: the two possible DIRECTIONS of post-introduction spread under a single
    arrival, against the two-arrival alternative. Design settled with Lican
    2026-09-30; see notes_wp3_abc_state.md section 6.6.9.

    NO --winner, BUT THIS ROUND IS CONCEPTUALLY DOWNSTREAM OF R3. The source
    arm is hardcoded as Australia aggregated because that is exactly what R3
    resolved (scenario 4, USA a secondary introduction from Australia,
    posterior 0.850, LDA-confirmed). It is fixed by design rather than
    parameterised by a winner, so NEEDS_WINNER is empty -- but if R3's answer
    ever changed, population 1 here would be the wrong source.

    WHY NOT "WHICH AUSTRALIAN DEME" (the old R5a). Deliberately deferred:
    R4.1 left the direction of the within-Australia history unidentifiable
    (section 6.6.8), so conditioning on a specific deme would inherit an
    unresolved background. Australia aggregated is the one Australian entity
    whose relationship to North America is actually settled.

    S2 AND S3 ARE EXACT MIRRORS. Same parameter names, same count, same prior
    volume: `ts1` is always the OLDER, first dispersal step and `ts2` the
    second, whichever end the founders landed at. That is why they can share
    the names -- and with them the conditions and the priors -- without either
    being favoured. A vote between them is data, not design asymmetry, which
    is the trap build_R4a fell into (its founder bottleneck differed between
    topologies and the forest ended up voting on the bottleneck).

    THE BOTTLENECK STRUCTURE IS IDENTICAL IN ALL THREE, for the same reason
    build_R4b made it identical across its topologies: all three US demes get
    `varNe tb <p> Nb<p>`, even in S1 where east is a meeting of two fronts
    rather than a founding. Letting the resize structure differ would give the
    forest a non-topological cue to vote on.

    THE STATISTICS FINALLY POINT AT THE QUESTION. Four populations keep the
    full set under the cap (118 against ~150), so sumstats_block does not prune
    and all twelve F3 triplets survive. Unlike R4.1 -- which carried 36
    statistics of an admixture test without a single admixture in its menu
    (section 6.6.8) -- S1 here posits a real admixture, so F3m_3.2.4 =
    f3(east; Florida, midWest) is literally the discriminating statistic:
    strongly negative if east is a mixture, non-negative under both serial
    trees.

    PRIORS STAY WIDE ON PURPOSE. R3 identified tiU at [41, 84] (41% of its
    prior) and importing that would be tempting, but it was estimated under a
    SINGLE-introduction model; feeding it into a round whose S1 posits two is
    circular and would bias against S1 by construction. Same box for tiM as for
    tiU, and ta shares ts1/ts2's box, so the three scenarios carry matched
    prior volume.
    """
    scs = []
    ne = ["N1", "Nd2", "Nd3", "Nd4"]

    def founded(ne_list):
        sc = Scenario(ne_list)
        for p in (1, 2, 3, 4):
            sc.sample(p)
        # Same resize on the same three demes at the same time in all three
        # scenarios -- see the note above.
        return (sc.varne("tb", 2, "Nb2").varne("tb", 3, "Nb3")
                  .varne("tb", 4, "Nb4"))

    # S1: two arrivals, east is where they met.
    s1 = founded(ne)
    s1.split("ta", 3, 2, 4, "ra")   # east = ra*Florida + (1-ra)*midWest
    s1.merge("tiU", 1, 2)           # Florida <- Australia
    s1.merge("tiM", 1, 4)           # midWest <- Australia
    scs.append(s1)

    # S2: one arrival at Florida, spreading west.
    s2 = founded(ne)
    s2.merge("ts2", 3, 4)           # midWest <- east
    s2.merge("ts1", 2, 3)           # east    <- Florida
    s2.merge("tiU", 1, 2)           # Florida <- Australia
    scs.append(s2)

    # S3: one arrival at midWest, spreading east. The mirror of S2.
    s3 = founded(ne)
    s3.merge("ts2", 3, 2)           # Florida <- east
    s3.merge("ts1", 4, 3)           # east    <- midWest
    s3.merge("tiU", 1, 4)           # midWest <- Australia
    scs.append(s3)

    # Every varNe bounded DIRECTLY below the event that dissolves its
    # population, never only through another condition -- the rule
    # validate_event_order enforces and the bug that cost job 407707.
    #   S1 only : ta>tb  tiU>ta  tiM>ta  tiM>tb
    #   S2 + S3 : ts2>tb ts1>ts2 ts1>tb  tiU>ts1
    #   all three: tiU>tb
    # A condition naming a parameter a scenario does not declare is silently
    # skipped, which here is exactly what is wanted: the ts1/ts2 block reaches
    # the two mirrors and nothing else, the ta/tiM block reaches S1 alone.
    conditions = ["ta>tb", "tiU>ta", "tiM>ta", "tiM>tb",
                  "ts2>tb", "ts1>ts2", "ts1>tb", "tiU>ts1",
                  "tiU>tb"]
    return scs, conditions


# R1b and R4a are still listed so the module stays self-documenting, but no
# stage named R1b or R4a exists in design.json any more, so neither is ever
# invoked. See the retirement notes above build_R1b and build_R4a.
BUILDERS = {
    "R1": build_R1, "R1b": build_R1b, "R2": build_R2,
    "R3": build_R3, "R4a": build_R4a,
    "R4w": build_R4w, "R4e": build_R4e, "R4c": build_R4c,
    "R4j": build_R4j,
    "R4.1": build_R41,
    "R4b": build_R4b,
    "R5": build_R5,
}
NEEDS_WINNER = {"R1": [], "R1b": ["R1"], "R2": ["R1"],
                "R3": ["R1", "R2"], "R4a": ["R1", "R2"],
                "R4w": [], "R4e": [], "R4c": [], "R4j": [], "R4.1": [],
                "R4b": ["R1", "R3"], "R5": []}

# Populations the round is ABOUT, used to pick which F3 triplets survive when
# the full statistic set exceeds what DIYABC can write (see sumstats_block).
# Indices match each stage's population order in abc_design.R$stages.
FOCAL_POPS = {
    "R1": None, "R1b": None,
    "R2":  [4],            # Australia
    "R3":  [4, 5],         # Australia, North America
    "R4a": [2, 3, 4],      # the three Australian metapopulations
    "R4w": [3], "R4e": [4], "R4c": [5],   # this sub-round's own deme
    "R4j": [2, 3, 4],      # the three Australian demes, jointly
    "R4.1": [3, 4, 5],     # idem, with Spain at 2 as a nuisance leaf
    "R4b": [2, 3, 4],      # Florida, east, midWest
    "R5":  [2, 3, 4],      # idem, with Australia at 1 as the source
}


# --------------------------------------------------------------------------

def validate_event_order(scenarios, conditions, stage):
    """Refuse to write a header whose varNe can outlive the population it resizes.

    DIYABC evaluates a condition only for the scenarios that declare EVERY
    parameter it names, so a CHAIN of conditions constrains a pair only in the
    scenarios carrying the whole chain. R4a shipped to job 407707 with
    ts1>tb, ts2>ts1, ti>ts2, which pins tb below ts2 only through ts1 -- and its
    star topologies never declare ts1. 24.2% of their records (285 of 1178) came
    back with ts2 < tb: the founder resize firing on demes a merge had already
    dissolved. The two chain scenarios had 0 violations in 795 records, which is
    why the bug survived every inspection of the topologies.

    THE INVARIANT IS A PARTIAL ORDER, NOT A TOTAL ONE. Events are read backwards
    in time and `t merge A B` absorbs B into A, so B does not exist past t: every
    varNe on B must be strictly earlier. Nothing else needs ordering -- R3 leaves
    the Australian and North American bottleneck times unordered against each
    other, which is correct, since they are independent invasions of different
    populations. Demanding a total order flags that as a bug and it is not one.
    """
    def closure(pairs):
        reach = {}
        for a, b in pairs:
            reach.setdefault(a, set()).add(b)
            reach.setdefault(b, set())
        changed = True
        while changed:
            changed = False
            for a in list(reach):
                for b in list(reach[a]):
                    for c in reach.get(b, ()):
                        if c not in reach[a]:
                            reach[a].add(c)
                            changed = True
        return reach

    problems = []
    for idx, sc in enumerate(scenarios, start=1):
        resizes, absorbed, times = [], {}, set()
        for ev in sc.events:
            f = ev.split()
            if len(f) >= 3 and f[1] == "varNe":
                resizes.append((f[0], int(f[2])))
                times.add(f[0])
            elif len(f) >= 4 and f[1] == "merge":
                absorbed.setdefault(int(f[3]), []).append(f[0])
                times.add(f[0])
            elif len(f) >= 5 and f[1] == "split":
                # "t split i j k r" dissolves i just as surely as a merge does:
                # backwards in time i stops existing at t and its lineages go to
                # j and k. A varNe on i at or after t is the same silent no-op.
                absorbed.setdefault(int(f[2]), []).append(f[0])
                times.add(f[0])

        pairs = set()
        for cond in conditions:
            op = ">" if ">" in cond else ("<" if "<" in cond else None)
            if op is None:
                continue
            a, b = [x.strip() for x in cond.split(op, 1)]
            if a in times and b in times:
                pairs.add((a, b) if op == ">" else (b, a))
        reach = closure(pairs)

        for t_resize, pop in resizes:
            for t_merge in absorbed.get(pop, []):
                if t_resize == t_merge:
                    problems.append(
                        "%s scenario %d: varNe on pop %d and the merge that "
                        "dissolves it are both at %s, so the resize lasts zero "
                        "generations" % (stage, idx, pop, t_merge))
                elif t_resize not in reach.get(t_merge, ()):
                    problems.append(
                        "%s scenario %d: nothing forces %s < %s, so the varNe on "
                        "pop %d can fire after the merge that dissolves it"
                        % (stage, idx, t_resize, t_merge, pop))

    if problems:
        raise SystemExit(
            "abc_build: REFUSING to write %s -- event order is not enforced:\n  %s\n"
            "Add a condition naming only parameters the affected scenarios "
            "declare; a chain through a parameter they skip does not reach them."
            % (stage, "\n  ".join(problems)))


def condition_coverage(scenarios, conditions, stage):
    """Which scenarios each condition actually constrains.

    DIYABC applies a condition only to the scenarios that declare EVERY
    parameter it names, and says nothing when it drops one. That is not
    avoidable -- a ghost-only ordering cannot be stated in a scenario with no
    ghost -- so the requirement is that every omission be INTENDED. This
    returns the map so the build prints it, and refuses outright on a condition
    that reaches no scenario at all, which is what a typo or a half-finished
    rename looks like.
    """
    rows = []
    for cond in conditions:
        op = ">" if ">" in cond else ("<" if "<" in cond else None)
        if op is None:
            raise SystemExit("abc_build: %s: condition %r has no operator"
                             % (stage, cond))
        a, b = [x.strip() for x in cond.split(op, 1)]
        hits = []
        for i, sc in enumerate(scenarios, start=1):
            names = set(sc.ne_names) | set(sc.used)
            if a in names and b in names:
                hits.append(i)
        rows.append((cond, hits))

    dead = [c for c, h in rows if not h]
    if dead:
        raise SystemExit(
            "abc_build: REFUSING to write %s -- condition(s) that no "
            "scenario declares in full, so DIYABC would drop them entirely:\n"
            "  %s" % (stage, "\n  ".join(dead)))
    return rows


# --------------------------------------------------------------------------

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--design", required=True, help="design.json from abc_design.R")
    ap.add_argument("--stage", required=True, choices=sorted(BUILDERS))
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--winner", action="append", default=[],
                    help="STAGE=K, repeatable; the model chosen in an earlier round")
    # STEP 3 of the canonical pipeline (the posterior check) and the LDA dumps
    # both need a header holding exactly ONE scenario. Writing those by hand is
    # what the skill calls the single-scenario-header trap: the prior block
    # shrinks to that scenario's parameters while the condition block still
    # names all of them, and DRAW UNTIL then spins forever on a parameter that
    # was never declared -- a hang of the harness, not of the model, and one
    # that has already produced a false positive here. Doing it through the
    # builder makes that impossible: conditions are filtered by the same
    # coverage rule DIYABC itself applies.
    ap.add_argument("--only-scenario", type=int, default=None, metavar="K",
                    help="emit a header with scenario K alone (1-based), "
                         "keeping only the conditions K actually declares")
    # Narrowing priors to the posterior is the whole point of step 3, and the
    # posterior lives in abcranger output, not in design.json.
    ap.add_argument("--prior", action="append", default=[], metavar="NAME=LO,HI",
                    help="override one prior's bounds, repeatable")
    args = ap.parse_args()

    with open(args.design) as fh:
        d = json.load(fh)

    win = {}
    for w in args.winner:
        k, v = w.split("=", 1)
        win[k] = int(v)
    for need in NEEDS_WINNER[args.stage]:
        if need not in win:
            raise SystemExit("abc_build: stage %s needs --winner %s=<k>"
                             % (args.stage, need))

    stage = d["stages"][args.stage]
    built = BUILDERS[args.stage](d, win) if NEEDS_WINNER[args.stage] \
        else BUILDERS[args.stage](d)
    # A builder may return a third element: priors that REPLACE the generic
    # table for this stage only. That is how a round inherits the posterior of
    # the round before it -- design.json holds one prior per parameter name and
    # cannot, so the narrowing has to live next to the scenarios it belongs to.
    # Stage overrides win over design.json by construction.
    if len(built) == 3:
        scenarios, conditions, overrides = built
    else:
        scenarios, conditions = built
        overrides = {}
    validate_event_order(scenarios, conditions, args.stage)
    coverage = condition_coverage(scenarios, conditions, args.stage)
    for cond, hits in coverage:
        sys.stderr.write("abc_build: %s condition %-10s -> scenarios %s%s\n"
                         % (args.stage, cond,
                            ",".join(str(h) for h in hits),
                            "" if len(hits) == len(scenarios) else "  (partial)"))

    # --only-scenario AFTER validation, so the checks still see the full set and
    # a bug in a scenario we are not emitting still gets caught.
    if args.only_scenario is not None:
        k = args.only_scenario
        if not 1 <= k <= len(scenarios):
            raise SystemExit("abc_build: --only-scenario %d out of range "
                             "(stage %s has %d)" % (k, args.stage, len(scenarios)))
        keep = scenarios[k - 1]
        names = set(keep.ne_names) | set(keep.used)
        kept_conditions = []
        for cond in conditions:
            op = ">" if ">" in cond else "<"
            a, b = [x.strip() for x in cond.split(op, 1)]
            if a in names and b in names:
                kept_conditions.append(cond)
            else:
                sys.stderr.write("abc_build: %s --only-scenario %d DROPS "
                                 "condition %s (scenario %d does not declare "
                                 "both operands)\n" % (args.stage, k, cond, k))
        scenarios, conditions = [keep], kept_conditions
        sys.stderr.write("abc_build: %s emitting scenario %d alone, "
                         "%d of the original conditions kept\n"
                         % (args.stage, k, len(conditions)))

    prior_defs = dict(d["priors"])
    prior_defs.update(overrides)
    for spec_str in args.prior:
        name, bounds = spec_str.split("=", 1)
        lo, hi = [float(x) for x in bounds.split(",")]
        if name not in prior_defs:
            raise SystemExit("abc_build: --prior names %r, which has no "
                             "prior to override" % name)
        old = prior_defs[name]
        # Keep the type (N/T/A) and the distribution shape; replace the bounds
        # only. A posterior interval does not change what kind of quantity a
        # parameter is, and silently switching LU to UN would change the mass.
        prior_defs[name] = (old[0], lo, hi, old[3] if len(old) > 3 else "UN")
        sys.stderr.write("abc_build: %s prior --prior %-5s %s[%s,%s] "
                         "(was [%s,%s])\n"
                         % (args.stage, name, prior_defs[name][3], lo, hi,
                            old[1], old[2]))
    priors = order_priors(scenarios, prior_defs)
    for name, spec in priors:
        if name in overrides:
            sys.stderr.write("abc_build: %s prior OVERRIDE %-5s %s[%s,%s]\n"
                             % (args.stage, name, spec[3] if len(spec) > 3 else "UN",
                                spec[1], spec[2]))
    n_sampled = stage["n_sampled"]
    # The invaded ranges are always the last sampled populations in a stage's
    # population order (see `stages` in abc_design.R), so they are the focal
    # ones for the F3 admixture statistics when the full triplet set is too big.
    focal = FOCAL_POPS.get(args.stage)
    stats_full, n_full = sumstats_block(n_sampled, focal)
    stats_min, n_min = ["HWm 1"], 1

    sdir = os.path.join(args.outdir, args.stage)
    if not os.path.isdir(sdir):
        os.makedirs(sdir)

    snp = stage["snp_basename"]
    n_loci = stage["n_loci"]
    # The newline argument IS LOAD-BEARING. Built on Windows a plain
    # open(..., "w") writes CRLF, and DIYABC then reads its own first
    # header line -- the name of the SNP file -- with a trailing carriage
    # return, looks for "R1.snp<CR>", and dies with "data file not found".
    # The message blames the data file rather than the header that named
    # it. The cluster rebuilds these headers under Linux and never sees
    # this, so it only surfaces when the pipeline is exercised locally.
    with io.open(os.path.join(sdir, "header.txt"), "w",
                 encoding="utf-8", newline="\n") as fh:
        fh.write(render_header(snp, scenarios, priors, conditions, n_loci,
                               stats_min, n_min))
    with io.open(os.path.join(sdir, "headerRF.txt"), "w",
                 encoding="utf-8", newline="\n") as fh:
        fh.write(render_header(snp, scenarios, priors, conditions, n_loci,
                               stats_full, n_full))

    meta = {"stage": args.stage, "winners_used": win,
            "only_scenario": args.only_scenario,
            "prior_overrides": args.prior,
            "n_scenarios": len(scenarios), "n_params": len(priors),
            "n_sumstats": n_full, "n_loci": n_loci, "snp": snp}
    with open(os.path.join(sdir, "stage_meta.json"), "w") as fh:
        json.dump(meta, fh, indent=2)
    sys.stderr.write("abc_build: wrote %s (%d scenarios, %d params, %d stats)\n"
                     % (sdir, len(scenarios), len(priors), n_full))


if __name__ == "__main__":
    main()
