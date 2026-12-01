#!/usr/bin/env python3
# fsc2_sfs.py  Observed joint (pairwise) folded SFS for fastsimcoal2
# Revision item G2.4 (Molecular Ecology resubmission). See admin_docs/PLAN.md WP3.
#
# fastsimcoal2 fits a demographic model to the OBSERVED site frequency
# spectrum. This module builds it for the three populations that carry the
# question -- Italy (native reference), Australia and North America -- from the
# same coding-excluded neutral site list that modules 17/18/19/20 use, so every
# demographic result in the paper rests on one site set.
#
# THREE THINGS THAT ARE NOT "JUST COUNT ALLELES"
#
# 1. JOINT PROJECTION, NOT MARGINAL. Module 18 projects each population's SFS
#    down independently. A *joint* spectrum cannot do that: a site contributes
#    only if it can be projected in ALL THREE populations at once, so the
#    retained site count is strictly smaller than any marginal one. Reporting
#    the marginal count here would overstate the data behind the fit.
#
# 2. THE MONOMORPHIC BIN CARRIES Ne. The [0,0] cell counts invariant callable
#    sites, and theta = 4*Ne*mu*L is read off the ratio of polymorphic to
#    monomorphic sites. Drop it (or leave fsc2 to guess it) and Ne is
#    unidentifiable -- only ratios of parameters remain. L comes from module
#    17's non-coding callable-site total, scaled by the projection survival
#    rate, exactly as module 18 does it.
#
# 3. FOLDING IS GLOBAL, NOT PER POPULATION. The minor allele is defined on the
#    POOLED sample. Folding per population would make the two axes of a joint
#    spectrum refer to different alleles, which silently destroys the
#    covariance structure that identifies the topology.
#
# Usage:
#   python3 fsc2_sfs.py --acdir 00_shared_preProcessingAndAnalysis/03_furtherProcessing/allele_counts \
#       --sites 00_shared_preProcessingAndAnalysis/03_furtherProcessing/neutral_noncoding/noncoding_sites.tsv \
#       --pops Italy Australia USA --project 0.9 \
#       --L-total <callable non-coding sites> --prefix 06_simulations/fsc2/files/OT
#
# Inputs:  00_shared_preProcessingAndAnalysis/03_furtherProcessing/allele_counts/<pop>/all_sites_ac.tsv   (CHROM POS AC AN)
#          00_shared_preProcessingAndAnalysis/03_furtherProcessing/neutral_noncoding/noncoding_sites.tsv
# Outputs: <prefix>_jointMAFpop<j>_<i>.obs  for every pair i<j
#          <prefix>_sfs_meta.json

import argparse
import json
import os
import sys
from math import lgamma


def log_choose(n, k):
    if k < 0 or k > n:
        return None
    return lgamma(n + 1) - lgamma(k + 1) - lgamma(n - k + 1)


def hyper_pmf(j, ac, an, m):
    """P(j derived copies | drawing m of an chromosomes, ac derived)."""
    a = log_choose(ac, j)
    b = log_choose(an - ac, m - j)
    c = log_choose(an, m)
    if a is None or b is None or c is None:
        return 0.0
    import math
    return math.exp(a + b - c)


def read_ac(path):
    """(chrom, pos) -> (ac, an)."""
    d = {}
    with open(path) as fh:
        for line in fh:
            f = line.split()
            if len(f) < 4:
                continue
            d[(f[0], f[1])] = (int(f[2]), int(f[3]))
    return d


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--acdir", required=True)
    ap.add_argument("--sites", required=True)
    ap.add_argument("--pops", nargs="+", required=True)
    ap.add_argument("--project", type=float, default=0.9)
    ap.add_argument("--L-total", type=float, required=True,
                    help="callable non-coding sites (module 17), for the [0,0] bin")
    ap.add_argument("--prefix", required=True)
    # D6 (2026-10-13): chr8 is the X and the AC tables count males as diploid, so
    # it must be dropped; chr5 (polymorphic inversion) optionally too. L-total is
    # scaled by the share of requested sites that survive the exclusion -- the
    # same "RAD loci are near-random with respect to the partition" assumption
    # module 17 uses for the non-coding share of L.
    ap.add_argument("--exclude-chroms", nargs="*", default=["chr8"])
    args = ap.parse_args()

    pops = args.pops
    ac = {p: read_ac(os.path.join(args.acdir, p, "all_sites_ac.tsv")) for p in pops}

    keep = []
    with open(args.sites) as fh:
        for line in fh:
            f = line.split()
            if len(f) >= 2:
                keep.append((f[0], f[1]))
    n_req = len(keep)
    excl = set(args.exclude_chroms)
    keep = [s for s in keep if s[0] not in excl]
    args.L_total *= len(keep) / n_req
    sys.stderr.write("22_fsc2_sfs: %d non-coding sites requested, %d after excluding %s; L-total -> %.0f\n"
                     % (n_req, len(keep), sorted(excl), args.L_total))

    # Projection target per population: a fixed fraction of the maximum number
    # of called chromosomes, rounded down to an even number (diploids).
    m = {}
    an_max = {p: max(v[1] for v in ac[p].values()) for p in pops}
    for p in pops:
        mm = int(an_max[p] * args.project)
        m[p] = mm - (mm % 2)
    sys.stderr.write("22_fsc2_sfs: projecting to %s (max AN %s)\n"
                     % (m, an_max))

    # Joint spectra, one per pair, as dense lists of floats.
    pairs = [(i, j) for i in range(len(pops)) for j in range(i + 1, len(pops))]
    spec = {(i, j): [[0.0] * (m[pops[i]] + 1) for _ in range(m[pops[j]] + 1)]
            for i, j in pairs}

    # Projection weights depend only on (ac, an, m), and RAD data has very few
    # distinct (ac, an) pairs relative to the number of sites, so caching them
    # collapses most of the remaining work.
    pmf_cache = {}
    PMF_EPS = 1e-12

    n_used = 0
    n_drop_an = 0
    n_missing = 0
    for site in keep:
        rec = []
        ok = True
        for p in pops:
            v = ac[p].get(site)
            if v is None:
                ok = False
                n_missing += 1
                break
            if v[1] < m[p]:
                ok = False
                n_drop_an += 1
                break
            rec.append(v)
        if not ok:
            continue

        # Global folding: if the pooled derived-allele count is the majority,
        # swap so that every population's axis refers to the same minor allele.
        tot_ac = sum(a for a, _ in rec)
        tot_an = sum(n for _, n in rec)
        if 2 * tot_ac > tot_an:
            rec = [(n - a, n) for a, n in rec]

        # Per-population projection distribution over 0..m[p], kept SPARSE.
        # The hypergeometric mass concentrates in an O(sqrt(m)) window around
        # ac*m/an, so >99.99% of the (m+1) entries are numerically zero. Dense
        # outer products over the full grid would be ~1.5e9 multiplications for
        # this dataset -- hours in pure Python for no numerical gain.
        dist = []
        for p, (a, n) in zip(pops, rec):
            key = (a, n, m[p])
            d = pmf_cache.get(key)
            if d is None:
                d = [(j, w) for j, w in
                     ((j, hyper_pmf(j, a, n, m[p])) for j in range(m[p] + 1))
                     if w > PMF_EPS]
                pmf_cache[key] = d
            dist.append(d)

        for i, j in pairs:
            di, dj = dist[i], dist[j]
            row = spec[(i, j)]
            for bj, wj in dj:
                r = row[bj]
                for bi, wi in di:
                    r[bi] += wi * wj
        n_used += 1

    sys.stderr.write("22_fsc2_sfs: %d sites retained, %d dropped (AN too low), "
                     "%d not present in every population\n"
                     % (n_used, n_drop_an, n_missing))
    if n_used == 0:
        raise SystemExit("22_fsc2_sfs: no site survived joint projection")

    # Monomorphic bin: total callable sites scaled by the projection survival
    # rate, minus the polymorphic mass that actually landed in the spectrum.
    surv = float(n_used) / len(keep)
    L_eff = args.L_total * surv
    for i, j in pairs:
        poly = sum(sum(r) for r in spec[(i, j)])
        spec[(i, j)][0][0] += max(0.0, L_eff - poly)

    outs = []
    for i, j in pairs:
        path = "%s_jointMAFpop%d_%d.obs" % (args.prefix, j, i)
        with open(path, "w") as fh:
            fh.write("1 observations\n")
            fh.write("\t" + "\t".join("d%d_%d" % (i, k)
                                      for k in range(m[pops[i]] + 1)) + "\n")
            for bj, row in enumerate(spec[(i, j)]):
                fh.write("d%d_%d\t" % (j, bj) +
                         "\t".join("%.6f" % v for v in row) + "\n")
        outs.append(path)
        sys.stderr.write("22_fsc2_sfs: wrote %s\n" % path)

    meta = {"pops": pops, "projected_to_genes": {p: m[p] for p in pops},
            "max_an": an_max, "n_sites_requested": len(keep),
            "n_sites_retained": n_used, "projection_survival": surv,
            "L_total_noncoding": args.L_total, "L_effective": L_eff,
            "files": outs}
    with open(args.prefix + "_sfs_meta.json", "w") as fh:
        json.dump(meta, fh, indent=2)


if __name__ == "__main__":
    main()
