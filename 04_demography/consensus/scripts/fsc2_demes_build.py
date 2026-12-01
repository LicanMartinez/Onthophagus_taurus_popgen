"""fsc2_demes_build.py  fsc2 free estimation with ONE Australian deme in place of Australia (PLAN D19).

Same model as fsc2_profile_build.py (Italy -> Australia -> North America, instant drop to NB at
founding then exponential growth, sizes in genes, mu = 2.8e-9, monomorphic class kept), but both
founding times are free (T_U in [40, 150], T_A = T_U + DAU) and the Australian sample is one deme:
  Australia_East (18 ind., projected to 32 genes) or Australia_WestCanberra (20 ind. pooled, 36 genes).
Joint SFS from fsc2_sfs.py on 04_demography/consensus/files/fsc2_demes/ac/ (WestCanberra = West + Canberra
allele counts summed per site). Likelihoods of the two versions are on different data: compare the fitted
trajectories, never the lnL.

  python 04_demography/consensus/scripts/fsc2_demes_build.py
Output: 04_demography/consensus/files/fsc2_demes/inputs/<deme>/{OT.tpl, OT.est, OT_jointMAFpop*.obs}
"""
import json, os, shutil

BASE = "04_demography/consensus/files/fsc2_demes"
MU = 2.8e-9

TPL = """//Parameters for the coalescence simulation program : fastsimcoal
3 samples to simulate :
//Population effective sizes (number of genes)
NITA$
NAUS$
NUSA$
//Samples sizes and samples age
{N0}
{N1}
{N2}
//Growth rates : negative growth implies population expansion
0
GRA$
GRU$
//Number of migration matrices : 0 implies no migration between demes
0
//historical event: time, source, sink, migrants, new deme size, new growth rate, migration matrix index
4 historical event
TFU$ 2 1 1 1 GRA$ 0
TFU$ 2 2 0 1 0 0
TFA$ 1 0 1 1 0 0
TFA$ 1 1 0 1 0 0
//Number of independent loci [chromosome]
1 0
//Per chromosome: Number of contiguous linkage Block
1
//per Block: data type, num loci, rec. rate and mut rate
FREQ 1 0 {MU}
"""

EST = """// fsc2 free estimation, Australian deme {D} (consensus_demography, PLAN D19)
[PARAMETERS]
//#isInt? #name #dist. #min #max #output
1  NITA$  logunif  10000  2000000  output
1  NAUS$  logunif  200  2000000  output
1  NUSA$  logunif  200  2000000  output
1  NBA$  logunif  4  200000  output
1  NBU$  logunif  4  200000  output
1  TFU$  unif  40  150  output
1  DAU$  unif  1  113  output bounded
[COMPLEX PARAMETERS]
1  TFA$ = TFU$ + DAU$  output
0  RATA$ = NBA$ / NAUS$  hide
0  LRA$ = log(RATA$)  hide
0  GRA$ = LRA$ / TFA$  output
0  RATU$ = NBU$ / NUSA$  hide
0  LRU$ = log(RATU$)  hide
0  GRU$ = LRU$ / TFU$  output
"""

out = os.path.join(BASE, "inputs")
if os.path.isdir(out):
    shutil.rmtree(out)
for deme in ("Australia_East", "Australia_WestCanberra"):
    src = os.path.join(BASE, deme)
    n = json.load(open(os.path.join(src, "OT_sfs_meta.json")))["projected_to_genes"]
    d = os.path.join(out, deme)
    os.makedirs(d)
    with open(os.path.join(d, "OT.tpl"), "w", newline="\n") as f:
        f.write(TPL.format(N0=n["Italy"], N1=n[deme], N2=n["USA"], MU=MU))
    with open(os.path.join(d, "OT.est"), "w", newline="\n") as f:
        f.write(EST.format(D=deme))
    for o in ("OT_jointMAFpop1_0.obs", "OT_jointMAFpop2_0.obs", "OT_jointMAFpop2_1.obs"):
        shutil.copy(os.path.join(src, o), d)
    print(deme, n)
