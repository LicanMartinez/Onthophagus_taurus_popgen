"""gone_subsample_prep.py  Random subsamples of one GONE ped/map, for the sample-size check (PLAN D19, 2026-10-28).

Is the Australian GONE discordance a matter of n? USA (103) recovers the bottleneck; Australian demes have
18-20. Each replicate draws N individuals without replacement and drops SNPs monomorphic in the subsample,
as the per-population prep does (plink --maf 1e-8), so a replicate looks like a real n = N population.

  python gone_subsample_prep.py <in_prefix> <out_dir> <N> <NREP> <seed>
Output: <out_dir>/USA_n<N>_r<RR>.{ped,map}
"""
import os, random, sys

pre, out, N, NREP, seed = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
os.makedirs(out, exist_ok=True)
rows = [l.split() for l in open(pre + ".ped")]
mp = [l.rstrip("\n") for l in open(pre + ".map")]
tag = os.path.basename(pre)
rng = random.Random(seed)
for r in range(1, NREP + 1):
    sub = rng.sample(rows, N)
    keep = []
    for j in range(len(mp)):
        a = {x for s in sub for x in (s[6 + 2 * j], s[7 + 2 * j]) if x != "0"}
        if len(a) > 1:
            keep.append(j)
    name = os.path.join(out, "%s_n%d_r%02d" % (tag, N, r))
    with open(name + ".ped", "w") as f:
        for s in sub:
            f.write(" ".join(s[:6] + [s[6 + 2 * j + k] for j in keep for k in (0, 1)]) + "\n")
    with open(name + ".map", "w") as f:
        f.write("\n".join(mp[j] for j in keep) + "\n")
    print(name, N, len(keep))
