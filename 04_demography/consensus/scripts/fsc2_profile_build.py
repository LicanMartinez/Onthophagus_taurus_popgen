"""fsc2_profile_build.py  Inputs for the fastsimcoal2 likelihood profile over founding time (PLAN D19, phase 2).

Model = the ABC topology (R2/R3 winners): Australia founded from Italy, North America
founded from Australia (bridgehead). At founding each invader drops instantly to a
founder size NB and then grows exponentially (continuously) to its current size, so
the growth rate is a derived parameter: log(NB / N) / T (backward in time, fsc2 sign).
No migration, no ghost. Sizes are in GENES (2 x diploid Ne), as fsc2 counts them.

Profile = the founding time of ONE invader is fixed at each grid value (written as a
literal into the .tpl/.est) and everything else is optimised, including the other
invader's founding time through a positive offset (bridgehead order T_U < T_A kept):
  (TA/TU were renamed TFA/TFU: "TA$" is a substring of "NITA$", which fsc2 rejects.)
  U_Txxx : T_U fixed, T_A = T_U + DAU (DAU in [1, TMAX - T_U])
  A_Txxx : T_A fixed, T_U = T_A - DUA (DUA in [1, T_A - TMIN_U])
Observed data: the 3-population folded joint SFS of G2.4 (neutral non-coding sites,
projected to 54 / 68 / 184 genes, monomorphic class included -> mu = 2.8e-9 sets the
absolute scale, no -0).

  python 04_demography/consensus/scripts/fsc2_profile_build.py
Output: 04_demography/consensus/files/fsc2_profile/inputs/<point>/{OT.tpl, OT.est, OT_jointMAFpop*.obs}
        04_demography/consensus/files/fsc2_profile/inputs/points.txt
"""
import os, shutil

OBS_DIR = "06_simulations/fsc2/files"
OUT = "04_demography/consensus/files/fsc2_profile/inputs"
MU = 2.8e-9
TMIN_U, TMAX = 40, 153
GRID_U = list(range(40, 151, 10))   # 40 .. 150
GRID_A = list(range(50, 151, 10))   # 50 .. 150
# OT_PROFILE_FINE=1 (2026-10-28): refinement around the NA optimum of the coarse profile (50, inside 50-60):
# NA founding 46-58 by 2 (50 and 60 already run), written to inputs_fine/ with points_fine.txt; Australia not refined
FINE = os.environ.get("OT_PROFILE_FINE") == "1"
if FINE:
    OUT = OUT + "_fine"
    GRID_U, GRID_A = [46, 48, 52, 54, 56, 58], []

TPL = """//Parameters for the coalescence simulation program : fastsimcoal
3 samples to simulate :
//Population effective sizes (number of genes)
NITA$
NAUS$
NUSA$
//Samples sizes and samples age
54
68
184
//Growth rates : negative growth implies population expansion
0
GRA$
GRU$
//Number of migration matrices : 0 implies no migration between demes
0
//historical event: time, source, sink, migrants, new deme size, new growth rate, migration matrix index
4 historical event
{TU} 2 1 1 1 GRA$ 0
{TU} 2 2 0 1 0 0
{TA} 1 0 1 1 0 0
{TA} 1 1 0 1 0 0
//Number of independent loci [chromosome]
1 0
//Per chromosome: Number of contiguous linkage Block
1
//per Block: data type, num loci, rec. rate and mut rate
FREQ 1 0 {MU}
"""

EST_HEAD = """// fsc2 profile point {PT} (consensus_demography, PLAN D19)
[PARAMETERS]
//#isInt? #name #dist. #min #max #output
1  NITA$  logunif  10000  2000000  output
1  NAUS$  logunif  200  2000000  output
1  NUSA$  logunif  200  2000000  output
1  NBA$  logunif  4  200000  output
1  NBU$  logunif  4  200000  output
"""


def write_point(name, tu, ta, offset_line):
    d = os.path.join(OUT, name)
    os.makedirs(d, exist_ok=True)
    with open(os.path.join(d, "OT.tpl"), "w", newline="\n") as f:
        f.write(TPL.format(TU=tu, TA=ta, MU=MU))
    est = EST_HEAD.format(PT=name) + offset_line + "\n[COMPLEX PARAMETERS]\n"
    if tu.endswith("$"):
        est += "1  TFU$ = {T} - DUA$  output\n".format(T=ta)
        tu_expr, ta_expr = "TFU$", ta
    else:
        est += "1  TFA$ = {T} + DAU$  output\n".format(T=tu)
        tu_expr, ta_expr = tu, "TFA$"
    # fsc2 evaluates ONE operation per complex parameter: log(a/b)/c written in one line
    # silently came out as a/b (smoke job 437099), so the growth rate is built in steps.
    est += "0  RATA$ = NBA$ / NAUS$  hide\n0  LRA$ = log(RATA$)  hide\n"
    est += "0  GRA$ = LRA$ / {TA}  output\n".format(TA=ta_expr)
    est += "0  RATU$ = NBU$ / NUSA$  hide\n0  LRU$ = log(RATU$)  hide\n"
    est += "0  GRU$ = LRU$ / {TU}  output\n".format(TU=tu_expr)
    with open(os.path.join(d, "OT.est"), "w", newline="\n") as f:
        f.write(est)
    for o in ("OT_jointMAFpop1_0.obs", "OT_jointMAFpop2_0.obs", "OT_jointMAFpop2_1.obs"):
        shutil.copy(os.path.join(OBS_DIR, o), d)
    return name


if os.path.isdir(OUT):
    shutil.rmtree(OUT)
pts = []
for t in GRID_U:
    pts.append(write_point("U_T%03d" % t, str(t), "TFA$",
                           "1  DAU$  unif  1  %d  output bounded" % (TMAX - t)))
for t in GRID_A:
    pts.append(write_point("A_T%03d" % t, "TFU$", str(t),
                           "1  DUA$  unif  1  %d  output bounded" % (t - TMIN_U)))
with open(os.path.join(OUT, "points_fine.txt" if FINE else "points.txt"), "w", newline="\n") as f:
    f.write("\n".join(pts) + "\n")
print("%d profile points -> %s" % (len(pts), OUT))
