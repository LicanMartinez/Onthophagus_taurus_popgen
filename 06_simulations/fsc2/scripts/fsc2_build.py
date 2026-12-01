#!/usr/bin/env python3
# fsc2_build.py  fastsimcoal2 model for the three populations that carry the
#                   demographic question, under the DIYABC-RF winning scenarios
# Revision item G2.4 (Molecular Ecology resubmission). See admin_docs/PLAN.md WP3.
#
# WHY A SEPARATE, SMALLER MODEL THAN THE DIYABC ONE
#
# DIYABC-RF chooses among topologies using all five sampled populations, which
# is the right thing for a model-CHOICE question. Parameter ESTIMATION is a
# different problem: it is driven by the joint site frequency spectrum, and the
# observed joint SFS only exists for the three populations that have per-site
# allele counts from module 16 (Italy, Australia, North America) -- the same
# three used by GONE (19) and Stairway Plot 2 (20). Fitting five demes to a
# three-deme spectrum would mean inventing data.
#
# That restriction costs nothing for the question fsc2 is being asked, because
# the estimated quantities that matter -- founding bottleneck size and duration
# in each invaded range, and the native effective size they are measured
# against -- all live in these three populations plus the ghost.
#
# THE GHOST SURVIVES INTO THIS MODEL. If DIYABC-RF picks a ghost or admixed
# source in R2/R3, the ghost is carried over as a deme with sample size 0.
# Dropping it "because it has no data" would push the unsampled source's
# divergence into the bottleneck estimate and make both invasions look more
# severe than they are.
#
# Deme order (fixed, and matched by fsc2_sfs.py --pops):
#   0 Italy   1 Australia   2 North America   3 ghost (only when needed)
#
# Usage:
#   python3 fsc2_build.py --r2-winner 1 --r3-winner 4 \
#       --samples 54 68 184 --design 06_simulations/abc/files/design.json \
#       --arena A0 --out 06_simulations/fsc2/files/OT
#
# Outputs: <out>.tpl  <out>.est  <out>_model.json

import argparse
import json

ITALY, AUS, USA, GHOST = 0, 1, 2, 3


# --- PRIORS COME FROM design.json, NEVER FROM THIS FILE ----------------------
# They used to be hardcoded here, and drifted: this file still carried DIYABC
# run 1's invasion times (TINTRO_A [45,60], TINTRO_U [40,58], DBOT [1,20]) long
# after run 2 widened them to [45,150] / [40,145] / [1,50] because 1 gen/yr is
# not defensible for the North American range (Rohner & Moczek 2020). Two model
# selectors that do not see the same parameter space cannot be compared, which
# is the entire premise of running fsc2 alongside DIYABC. So the boxes are read
# from the same design.json that DIYABC's headers are built from.
#
# TWO DELIBERATE TRANSFORMATIONS, both applied here and nowhere else:
#
#  (a) GENE COPIES. fsc2 counts haploid gene copies, DIYABC counts diploid
#      individuals, so every Ne box is DOUBLED on the way in. fsc2_model.R
#      halves the estimates on the way out.
#  (b) DURATIONS, NOT ABSOLUTE TIMES. Every ordering constraint in this model is
#      structural (see build()), so the younger times are derived as an older
#      time minus a positive duration. A duration box therefore cannot be
#      identical to DIYABC's absolute-time box; it is chosen so the DERIVED
#      absolute time spans the DIYABC box. Where the sum of two durations can
#      overshoot a ceiling DIYABC enforced with a condition, that is recorded in
#      the model JSON as `prior_deviations` rather than hidden.
#
# NOTE (fsc2 semantics, manual p.46): in -M estimation mode these are SEARCH
# ranges, not priors -- an unbounded upper limit grows 30% per cycle when hit.
# Whether to add the `bounded` keyword to pin the search to the DIYABC box is a
# design decision that belongs in the plan, not a default chosen here.


class Priors(object):
    def __init__(self, design_json):
        with open(design_json) as fh:
            self.d = json.load(fh)["priors"]
        self.deviations = []

    def box(self, name):
        e = self.d[name]
        return float(e[1]), float(e[2])

    def ne(self, name):
        lo, hi = self.box(name)
        return 2.0 * lo, 2.0 * hi          # diploid individuals -> gene copies

    def note(self, msg):
        self.deviations.append(msg)

# DIYABC scenario index -> source of the invasion, per round.
R2_SOURCE = {1: "italy", 2: "ghost", 3: "admix", 4: "spain"}
R3_SOURCE = {1: "italy", 2: "ghost", 3: "admix", 4: "australia"}


def build(r2, r3, samples, pri):
    src_a = R2_SOURCE[r2]
    src_u = R3_SOURCE[r3]
    needs_ghost = "ghost" in (src_a, src_u) or "admix" in (src_a, src_u)

    # "spain" cannot be represented here (Spain is not one of the three demes
    # with an observed SFS). Fall back to the ghost, which is what an
    # unsampled-in-this-model source IS, and record the substitution so the
    # manuscript reports it rather than hiding it.
    note = None
    if src_a == "spain":
        src_a, needs_ghost = "ghost", True
        note = ("R2 chose Spain, which is not one of the three demes with an "
                "observed joint SFS; represented in the fsc2 model as an "
                "unsampled source (ghost).")

    demes = [ITALY, AUS, USA] + ([GHOST] if needs_ghost else [])
    n_deme = len(demes)

    ne = ["NITA", "NAUS", "NUSA"] + (["NGHO"] if needs_ghost else [])
    samp = list(samples) + ([0] if needs_ghost else [])

    ev = []          # historical events
    params = []      # (isInt, name, lo, hi)
    complexp = []    # derived parameters

    def P(name, lo, hi, isint=1):
        params.append((isint, name, lo, hi))

    # --- TIME ORDERING IS STRUCTURAL, NOT A RULE ------------------------------
    # fastsimcoal2 has IGNORED the [RULES] section since v2.7 -- silently, with
    # only a warning. Writing "TINTRO_A > TBOT_A" there does nothing, the
    # sampler draws times in any order, and the run dies with
    #   "Error: deme 1 going extinct while still having remaining lineages"
    # once an introduction is drawn more recent than the bottleneck it is
    # supposed to precede. (Verified on 2026-08-11.)
    #
    # So every ordering constraint is expressed by CONSTRUCTION instead: only
    # the oldest time in each chain is a free parameter, and the younger ones
    # are it minus a strictly positive duration. This is not a workaround --
    # the durations are the quantities with a biological meaning (how many
    # generations the founding bottleneck lasted), so estimating them directly
    # is the better parameterisation anyway.

    # --- introductions --------------------------------------------------------
    # Times are documented, not free: Australia was stocked 1965-1975 and North
    # America was first recorded in Florida in 1971, against ~2020 sampling and
    # one generation per year.
    if src_u == "australia":
        # Secondary introduction: North America came out of Australia, so
        # Australia must be founded FIRST (i.e. deeper in the past).
        tiU_lo, tiU_hi = pri.box("tiU")
        tiA_lo, tiA_hi = pri.box("tiA")
        P("TINTRO_U", tiU_lo, tiU_hi)
        # DSEC has no DIYABC counterpart: there the two invasion times are drawn
        # independently and ordered by the condition block. Here the ordering is
        # structural, so the gap is the free quantity. Its box is the widest gap
        # the two DIYABC boxes admit, floored at 1 so the order is strict.
        P("DSEC", 1, max(1.0, tiA_hi - tiU_lo))
        complexp.append("1  TINTRO_A = TINTRO_U + DSEC  hide")
    else:
        P("TINTRO_A", *pri.box("tiA"))
        P("TINTRO_U", *pri.box("tiU"))

    # --- founding bottlenecks -------------------------------------------------
    # Each invaded population is small from its introduction until it recovers:
    # backwards in time it resizes to NBOT_x at TBOT_x and merges into its
    # source at TINTRO_x, so the bottleneck lasted DBOT_x generations.
    # TBOT_x = TINTRO_x - DBOT_x CAN GO NEGATIVE under run 2's boxes
    # (TINTRO_U from 40, DBOT to 50), which fsc2 rejects. Clamp the duration to
    # the smallest introduction time so the bottleneck always sits inside the
    # invaded population's own history, and record the clamp.
    for tag, deme in (("A", AUS), ("U", USA)):
        # The floor of TINTRO_x, which is NOT always the prior's lower bound:
        # in the secondary-introduction topology TINTRO_A is derived as
        # TINTRO_U + DSEC, so its floor is tiU's floor plus the minimum gap.
        if tag == "U":
            _t_lo = pri.box("tiU")[0]
        elif src_u == "australia":
            _t_lo = pri.box("tiU")[0] + 1
        else:
            _t_lo = pri.box("tiA")[0]
        if pri.box("tb")[1] >= _t_lo:
            pri.note("DBOT_%s capped at %g (DIYABC box was [%g, %g]) so that "
                     "TBOT_%s = TINTRO_%s - DBOT_%s stays positive."
                     % (tag, _t_lo - 1, pri.box("tb")[0], pri.box("tb")[1],
                        tag, tag, tag))
        P("DBOT_%s" % tag, pri.box("tb")[0], min(pri.box("tb")[1], _t_lo - 1))
        P("NBOT_%s" % tag, *pri.ne("Nb"))
        complexp.append("1  TBOT_%s = TINTRO_%s - DBOT_%s  hide" % (tag, tag, tag))
        complexp.append("0  RBOT_%s = NBOT_%s / N%s  hide"
                        % (tag, tag, "AUS" if tag == "A" else "USA"))
        ev.append("TBOT_%s %d %d 0 RBOT_%s 0 0" % (tag, deme, deme, tag))

    if src_a == "italy":
        ev.append("TINTRO_A %d %d 1 1 0 0" % (AUS, ITALY))
    elif src_a == "ghost":
        ev.append("TINTRO_A %d %d 1 1 0 0" % (AUS, GHOST))
    elif src_a == "admix":
        P("ADMIX_A", 0.05, 0.95, isint=0)
        ev.append("TINTRO_A %d %d ADMIX_A 1 0 0" % (AUS, ITALY))
        ev.append("TINTRO_A %d %d 1 1 0 0" % (AUS, GHOST))

    if src_u == "italy":
        ev.append("TINTRO_U %d %d 1 1 0 0" % (USA, ITALY))
    elif src_u == "ghost":
        ev.append("TINTRO_U %d %d 1 1 0 0" % (USA, GHOST))
    elif src_u == "admix":
        P("ADMIX_U", 0.05, 0.95, isint=0)
        ev.append("TINTRO_U %d %d ADMIX_U 1 0 0" % (USA, ITALY))
        ev.append("TINTRO_U %d %d 1 1 0 0" % (USA, GHOST))
    elif src_u == "australia":
        # Secondary introduction: North America founded out of Australia, so it
        # must coalesce into Australia BEFORE Australia reaches its own source.
        # Guaranteed by TINTRO_A = TINTRO_U + DSEC above.
        ev.append("TINTRO_U %d %d 1 1 0 0" % (USA, AUS))

    # --- ghost divergence -----------------------------------------------------
    # Again by construction: the ghost splits from Italy strictly before the
    # oldest introduction, and the ancestral resize is strictly older still.
    if needs_ghost:
        P("NGHO", *pri.ne("Ng"))
        # TGHOST = TINTRO_A + DGHOST must span DIYABC's tg box. TINTRO_A is at
        # most a few hundred generations against a floor of 1000, so the shift
        # is immaterial and the duration box is tg's own.
        P("DGHOST", *pri.box("tg"))
        complexp.append("1  TGHOST = TINTRO_A + DGHOST  hide")
        ev.append("TGHOST %d %d 1 1 0 0" % (GHOST, ITALY))

    # --- ancestral size -------------------------------------------------------
    P("NITA", *pri.ne("N1"))
    P("NAUS", *pri.ne("N1"))
    P("NUSA", *pri.ne("N1"))
    P("NANC", *pri.ne("Nanc"))
    # TANC = TGHOST + DANC. DIYABC bounds tanc above tg with a condition and
    # caps both at 400000; a sum of two durations cannot honour that ceiling, so
    # TANC can reach roughly twice it. Recorded, not hidden.
    _tanc_lo, _tanc_hi = pri.box("tanc")
    P("DANC", 1.0, _tanc_hi)
    if needs_ghost:
        pri.note("TANC = TGHOST + DANC can exceed DIYABC's tanc ceiling of %g "
                 "because the structural parameterisation estimates durations, "
                 "not absolute times." % _tanc_hi)
    if needs_ghost:
        complexp.append("1  TANC = TGHOST + DANC  hide")
    else:
        complexp.append("1  TANC = TINTRO_A + DANC  hide")
    complexp.append("0  RANC = NANC / NITA  hide")
    ev.append("TANC %d %d 0 RANC 0 0" % (ITALY, ITALY))

    return dict(n_deme=n_deme, ne=ne, samples=samp, events=ev, params=params,
                complexp=complexp, src_a=src_a, src_u=src_u,
                needs_ghost=needs_ghost, note=note,
                prior_deviations=list(pri.deviations))


def render_tpl(m, mu):
    # PARAMETER NAMES ARE BARE IN A .tpl -- no $...$ delimiters. Writing
    # "NITA" is not a syntax error: fsc2 accepts the file, fails to
    # substitute anything, and runs with EVERY DEME SIZE SET TO 0, which
    # surfaces much later as "deme N going extinct while still having remaining
    # lineages". Checked against the templates shipped in fsc28's own
    # "example files/" (2026-08-11).
    #
    # Ne here is in GENE COPIES (haploids), which is fsc2's convention and
    # twice the diploid Ne the rest of this pipeline reports. fsc2_model.R
    # converts on the way out.
    L = ["//Parameters for the coalescence simulation program : fastsimcoal",
         "%d samples to simulate :" % m["n_deme"],
         "//Population effective sizes (number of genes)"]
    L += m["ne"]
    L.append("//Samples sizes and samples age")
    L += [str(s) for s in m["samples"]]
    L.append("//Growth rates\t: negative growth implies population expansion")
    L += ["0"] * m["n_deme"]
    L.append("//Number of migration matrices : 0 implies no migration between demes")
    L.append("0")
    L.append("//historical event: time, source, sink, migrants, new deme size, "
             "new growth rate, migration matrix index")
    L.append("%d historical event" % len(m["events"]))
    L += m["events"]
    L.append("//Number of independent loci [chromosome]")
    L.append("1 0")
    L.append("//Per chromosome: Number of contiguous linkage Block")
    L.append("1")
    L.append("//per Block: data type, num loci, rec. rate and mut rate")
    # OUTEXP IS NOT DECORATION. Without it fsc2 completes the -M run and simply
    # never writes the expected SFS under the ML parameters; with it, every
    # estimation run drops one <obs-basename>.txt per observed spectrum
    # (manual p.36, p.51). Verified on 2.8.0.0, 2026-08-30: the same run went
    # from zero .txt files to three. The posterior-predictive check and the
    # block bootstrap of delta-lnL both read those files, so a .tpl built
    # without OUTEXP silently costs a whole re-fit to recover.
    L.append("FREQ 1 0 %g OUTEXP" % mu)
    return "\n".join(L) + "\n"


def validate_param_names(m):
    """Reject the two silent name bugs the fsc2 manual documents (p.39-43).

    SUBSTRING SPLICING: fsc2 substitutes parameter names by textual search, so a
    name that CONTAINS another gets the shorter one spliced into it -- NPOP and
    NPOP1 together produce silently wrong estimates and no error at all. The
    manual's fix is a terminator character; ours is to refuse to emit a model
    whose names collide, which costs nothing while the names stay distinct.

    (This is unrelated to the $...$ delimiters some tutorials show around names.
    A .tpl uses BARE names; wrapping them makes fsc2 substitute nothing and run
    with every deme size at 0, surfacing much later as "deme going extinct".)
    """
    names = [q[1] for q in m["params"]] + [c.split()[1] for c in m["complexp"]]
    dup = sorted(set(n for n in names if names.count(n) > 1))
    if dup:
        raise SystemExit("fsc2_build: duplicate parameter name(s): "
                         + ", ".join(dup))
    bad = [(a, b) for a in names for b in names if a != b and a in b]
    if bad:
        raise SystemExit(
            "fsc2_build: parameter name(s) contained in another, which fsc2 "
            "splices silently: " + ", ".join("%s in %s" % ab for ab in bad))
    dollar = [n for n in names if "$" in n]
    if dollar:
        raise SystemExit("fsc2_build: $ in parameter name(s): "
                         + ", ".join(dollar))


def model_id(arena, m, mig="M0", nat=None):
    """Canonical ID: the key that decides whether the two selectors picked the
    same model. The deep-refit stage fits the UNION of these strings, so a
    coincidence between the DIYABC winner and an fsc2 winner collapses into one
    run instead of being reported twice as if it were two results."""
    parts = [arena]
    if nat is not None:
        parts.append("nat%s" % nat)
    parts += ["srcA-%s" % m["src_a"], "srcU-%s" % m["src_u"], "mig%s" % mig]
    return ".".join(parts)


def render_est(m):
    L = ["// Priors and rules file", "// *** ONE PARAMETER PER LINE ***", "",
         "[PARAMETERS]",
         "//#isInt? #name #dist. #min #max #output"]
    for isint, name, lo, hi in m["params"]:
        if isint:
            L.append("1  %s  unif  %d  %d  output" % (name, int(lo), int(hi)))
        else:
            L.append("0  %s  unif  %.4f  %.4f  output" % (name, lo, hi))
    # No [RULES] section: fsc2 has ignored it since v2.7. Every ordering
    # constraint is built into [COMPLEX PARAMETERS] as a difference or a sum,
    # so it cannot be violated by the sampler. See build().
    L += ["", "[COMPLEX PARAMETERS]"] + m["complexp"]
    return "\n".join(L) + "\n"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--r2-winner", type=int, required=True)
    ap.add_argument("--r3-winner", type=int, required=True)
    ap.add_argument("--samples", nargs=3, type=int, required=True,
                    help="projected GENE copies for Italy Australia USA "
                         "(must match fsc2_sfs.py)")
    ap.add_argument("--design", required=True,
                    help="06_simulations/abc/files/design.json -- the SAME priors DIYABC "
                         "is built from (see the Priors class)")
    ap.add_argument("--arena", default="A0",
                    help="deme set this model is fitted in; likelihoods are "
                         "comparable only WITHIN an arena")
    ap.add_argument("--mig", default="M0", choices=("M0", "M1"),
                    help="migration family, for the canonical model ID")
    ap.add_argument("--mu", type=float, default=2.8e-9)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    pri = Priors(args.design)
    m = build(args.r2_winner, args.r3_winner, args.samples, pri)
    validate_param_names(m)
    mid = model_id(args.arena, m, mig=args.mig)
    # LF line endings: fsc2 tolerates CRLF (DIYABC does not), but these files are
    # written on Windows and read under WSL and on the cluster, and the driver
    # refuses stale results by hashing the .tpl+.est -- a line-ending flip would
    # invalidate every cached fit for no reason.
    with open(args.out + ".tpl", "w", newline="\n") as fh:
        fh.write(render_tpl(m, args.mu))
    with open(args.out + ".est", "w", newline="\n") as fh:
        fh.write(render_est(m))
    meta = {"model_id": mid, "arena": args.arena, "migration": args.mig,
            "prior_source": args.design,
            "prior_deviations": m["prior_deviations"],
            "r2_winner": args.r2_winner, "r3_winner": args.r3_winner,
            "australia_source": m["src_a"], "north_america_source": m["src_u"],
            "ghost_modelled": m["needs_ghost"], "samples_genes": args.samples,
            "mu": args.mu, "note": m["note"],
            "demes": ["Italy", "Australia", "USA"] +
                     (["ghost"] if m["needs_ghost"] else [])}
    with open(args.out + "_model.json", "w", newline="\n") as fh:
        json.dump(meta, fh, indent=2)
    print("fsc2_build: %s.tpl / .est  (%d demes, ghost=%s)"
          % (args.out, m["n_deme"], m["needs_ghost"]))
    print("fsc2_build: model_id " + mid)
    if m["note"]:
        print("fsc2_build: NOTE " + m["note"])
    for d in m["prior_deviations"]:
        print("fsc2_build: PRIOR DEVIATION " + d)


if __name__ == "__main__":
    main()
