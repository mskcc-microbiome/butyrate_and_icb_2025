# External University of Sydney Melanoma Cohort: per-patient dietary fiber from the figures of
# Simpson et al., Nat Med 2022 (PMID 36138151).
#
# Simpson et al. plot dietary fiber (DQES v3.2) for every surveyed patient but did not deposit the
# values. This script reads them out of the figure vectors in the article PDF and attaches each one
# to a patient. Every panel used is a main-text figure drawn as vector paths; no value is
# interpolated or modelled.
#
#   Fig. 2f   fiber against inverse Simpson diversity        63 surveyed patients
#   Fig. 2g   fiber against Ruminococcaceae abundance        the same 63, same fiber values
#   Fig. 2e   omega-3 against diversity                      cross-check on diversity
#   Fig. 3g   diversity against Ruminococcaceae (black) and
#             against Bacteroidaceae (grey)                  all 103 patients
#   Fig. 3i   Bacteroidaceae and Ruminococcaceae by country  marks the 71 Australians
#   Fig. 1b   diversity by response          ) not used in the matching; used afterwards
#   Fig. 1c   diversity by adverse outcome   ) to check that patients came out right
#
# Fig. 3g gives all three microbiome quantities per patient, which is what makes the patients
# separable; Fig. 2f and 2g then carry the fiber value, joined to Fig. 3g through the
# (diversity, Ruminococcaceae) pair they share. Our own 16S reconstruction (sydney_16s_dada2.R)
# supplies the same three quantities per sample, so patients are identified by assigning samples
# to Fig. 3g points one-to-one. Pathological response is not used in the matching.
#
# The article PDF is not distributed with this repository. Download it from the publisher
# (doi 10.1038/s41591-022-01965-2) and save it as data/simpson2022_nat_med.pdf; the panel locations
# below are page coordinates in that exact file, so its md5 is checked before anything is read.
#
# Environment: environment.yml in this folder. Run from the repo root:
#   python data_processing/sydney_fiber_recovery/sydney_fiber_recovery.py
#   -> data/sydney_melanoma_diet.tsv, data/sydney_fiber_match.tsv
import pymupdf, numpy as np, csv, sys, os, hashlib
from scipy.optimize import milp, LinearConstraint, Bounds, linear_sum_assignment as lsa
from scipy.sparse import lil_matrix
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from pdf_extract import panel

PDF, PDF_MD5 = "data/simpson2022_nat_med.pdf", "8b17e4cf37a2b37be9e8083f9c761403"
S16          = "data/sydney_16s_per_sample.tsv"
CLIN         = "data/sydney_melanoma_clinical.tsv"
OUT, CHAIN   = "data/sydney_melanoma_diet.tsv", "data/sydney_fiber_match.tsv"

if hashlib.md5(open(PDF, "rb").read()).hexdigest() != PDF_MD5:
    sys.exit(f"{PDF} is not the version these panel coordinates were read from (md5 {PDF_MD5})")

# Spread of our reconstruction against the published values, used to put the three quantities
# on one scale in the cost. Read off the agreement itself; not tuned to the answer.
SD = dict(D=0.5, R=0.4, B=0.4)
# The match cost is a sum of three squared SD-scaled differences, so for a correct match it is
# roughly chi-square with 3 degrees of freedom. COST_MAX drops candidates that are far off.
# A match is called confident when its cost is within the 99th percentile of that distribution
# (CONF_COST = 11.3) and forbidding the patient its fiber value makes the whole assignment worse
# by at least CONF_MARGIN = 4 (under the same model, a likelihood ratio of about e^2 = 7 in favour
# of the assigned value). These cutoffs only label confidence: every match is written, and the
# script stops if any of the 38 shotgun patients is not confident.
COST_MAX, CONF_COST, CONF_MARGIN = 400, 11.3, 4

doc = pymupdf.open(PDF); K = {"k": (0.0, 0.0, 0.0)}

# ==================================================================================
# THE PUBLISHED FIGURES
# ==================================================================================

E = np.array([o[1:] for o in panel(doc[3], ( 80, 220, 225, 312), K, (3.0, 3.5))[0]])
F = np.array([o[1:] for o in panel(doc[3], (275, 220, 415, 312), K, (3.0, 3.5))[0]])
G = np.array([o[1:] for o in panel(doc[3], (440, 220, 580, 312), K, (3.0, 3.5))[0]])
g3 = panel(doc[4], (55, 300, 205, 425), {"rum": (0, 0, 0), "bac": (0.7, 0.7, 0.7)}, (3.1, 3.6))[0]
BR = np.array([o[1:] for o in g3 if o[0] == "rum"]); GB = np.array([o[1:] for o in g3 if o[0] == "bac"])
BR = BR[~((BR[:, 1] > 45) & (BR[:, 0] > 25))]; GB = GB[~((GB[:, 1] > 45) & (GB[:, 0] > 25))]   # legend keys
assert (len(E), len(F), len(G), len(BR), len(GB)) == (63, 63, 63, 103, 103)

# 2f and 2g carry the same fiber values and 2f and 2e the same diversity values; both are read
# back rather than assumed, so the panels are known to plot the patients in a shared order.
dF = np.abs(np.sort(F[:, 0]) - np.sort(G[:, 0])).max()
dE = np.abs(np.sort(F[:, 1]) - np.sort(E[:, 1])).max()
print(f"2f vs 2g fiber agree to {dF:.4f} g/day; 2f vs 2e diversity to {dE:.4f} units")
assert dF < 0.01 and dE < 0.01

# A fiber value shared by two patients leaves the 2f-to-2g pairing ambiguous, so every pairing
# at that value is kept as a candidate and the Fig. 3g dots settle it.
diet = [dict(fiber=F[j, 0], D=F[j, 1], R=G[k, 1])
        for j in range(63) for k in np.where(np.abs(G[:, 0] - F[j, 0]) < 0.01)[0]]
black_diet = {}
for d in diet:
    for h in np.where((np.abs(BR[:, 0] - d["D"]) < 0.06) & (np.abs(BR[:, 1] - d["R"]) < 0.06))[0]:
        black_diet.setdefault(h, []).append(d)
diet_of = lambda h: black_diet[h][0] if black_diet.get(h) else None

# Fig. 3i plots Bacteroidaceae and Ruminococcaceae per patient split by country, so its
# Australian columns say which Fig. 3g markers belong to this cohort. The same values appear in
# both figures, so each column lands on its Fig. 3g counterpart essentially exactly.
I3 = {"A": (0.14, 0.24, 0.41), "N": (0.44, 0.68, 0.26)}
i_bac = panel(doc[4], ( 74, 470, 144, 575), I3, (1.5, 5.0), xvals="categorical")[0]
i_rum = panel(doc[4], (144, 470, 232, 575), I3, (1.5, 5.0), xvals="categorical")[0]
def australian(points, col, what):
    A = np.array(sorted(o[2] for o in points if o[0] == "A"))
    assert len(A) == 71, (what, len(A))
    r, c = lsa((A[:, None] - col[None, :]) ** 2)
    print(f"  Fig. 3i {what}: 71 Australian values placed on Fig. 3g to within "
          f"{np.sqrt(((A[r] - col[c]) ** 2)).max():.4f}")
    return set(c)
# Fig. 3i is one-dimensional, so where two patients share a Bacteroidaceae value it cannot say
# which is Australian. Committing to one of them is what ED Fig. 9a, which plots Bacteroidaceae
# against diversity, was able to avoid. Instead of choosing, the figure is read as a count: how
# many Australians carry each value. Every square with that value stays a candidate and the
# assignment may use at most that many, so the 16S fit settles the tie rather than a guess.
TOL = 0.01                                  # the two figures agree to ~0.002 pp
aus_vals = sorted(o[2] for o in i_bac if o[0] == "A")
assert len(aus_vals) == 71, len(aus_vals)
australian(i_bac, GB[:, 1], "Bacteroidaceae  ")
australian(i_rum, BR[:, 1], "Ruminococcaceae ")

# Cluster the Fig. 3g grey squares on Bacteroidaceae, then count how many Australians Fig. 3i
# puts at each cluster's value. A cluster holding more squares than Australians is one the
# Australians share with a Dutch patient.
grey_group, seen = [], set()
for l in np.argsort(GB[:, 1]):
    if l in seen: continue
    g = [int(m) for m in range(len(GB)) if abs(GB[m, 1] - GB[l, 1]) <= TOL]
    seen.update(g); grey_group.append((float(GB[l, 1]), g))
grey_group = [(v, g, sum(abs(a - v) <= TOL for a in aus_vals)) for v, g in grey_group]
assert sum(k for _, _, k in grey_group) == 71, sum(k for _, _, k in grey_group)
aus_grey = {l for _, g, k in grey_group if k for l in g}
tied = [(v, g, k) for v, g, k in grey_group if k and len(g) > k]
print(f"  {len(aus_grey)} grey squares admissible for 71 Australians; "
      f"{len(tied)} Bacteroidaceae value(s) shared with a Dutch patient"
      + ("".join(f"\n    value {v:.3f}: {len(g)} squares, {k} Australian" for v, g, k in tied)))

# A Fig. 3g black dot and grey square at the same x are the same patient's two markers. At a
# tied diversity the figure cannot say which pairs with which, so all combinations are kept.
cand = [(h, l) for h in range(103) for l in range(103)
        if abs(BR[h, 0] - GB[l, 0]) < 0.002 and l in aus_grey]
print(f"{len(cand)} (black, grey) Australian candidates; {sum(1 for h in range(103) if diet_of(h))} black dots carry diet data")

# ==================================================================================
# OUR 16S RECONSTRUCTION
# ==================================================================================

S = [r for r in csv.DictReader(open(S16), delimiter="\t") if int(r["sample_id"][4:]) <= 71]
clin = {r["sample_id"]: r for r in csv.DictReader(open(CLIN), delimiter="\t")}
ids = [s["sample_id"] for s in S]
sD = np.array([float(s["inv_simpson_unrarefied"]) for s in S])
sR = np.array([float(s["ruminococcaceae_pct"])    for s in S])
sB = np.array([float(s["bacteroidaceae_pct"])     for s in S])
print(f"{len(S)} Australian 16S profiles")

# ==================================================================================
# ASSIGNMENT
# ==================================================================================
# Each sample takes exactly one candidate and each black dot and grey square is used at most
# once. Squares and dots cannot be paired by a plain assignment because the pairing is itself
# unknown at tied diversity, so this is an integer program.

var, cost = [], []
for i in range(len(S)):
    for (h, l) in cand:
        c = (((sD[i] - (BR[h, 0] + GB[l, 0]) / 2) / SD["D"]) ** 2
             + ((sR[i] - BR[h, 1]) / SD["R"]) ** 2
             + ((sB[i] - GB[l, 1]) / SD["B"]) ** 2)
        if c <= COST_MAX: var.append((i, h, l)); cost.append(c)
cost = np.array(cost); nv = len(var)

glist = tied                              # one extra row per shared Bacteroidaceae value
A = lil_matrix((len(S) + 206 + len(glist), nv))
for v, (i, h, l) in enumerate(var):
    A[i, v] = 1; A[len(S) + h, v] = 1; A[len(S) + 103 + l, v] = 1
for gi, (_, grp, _) in enumerate(glist):
    for v, (_, _, l) in enumerate(var):
        if l in grp: A[len(S) + 206 + gi, v] = 1
A = A.tocsr()
lo = np.r_[np.ones(len(S)), np.zeros(206 + len(glist))]
hi = np.r_[np.ones(len(S) + 206), [k for _, _, k in glist]]

def solve(ub):
    r = milp(cost, constraints=LinearConstraint(A, lo, hi), integrality=np.ones(nv), bounds=Bounds(0, ub))
    return (r.x.round().astype(int), r.fun) if r.success else (None, np.inf)

x0, f0 = solve(np.ones(nv))
assert x0 is not None, "assignment infeasible"
pick = {var[v][0]: v for v in np.where(x0 == 1)[0]}

# Confidence: how much worse the whole assignment becomes when a patient is forbidden the fiber
# value it was given. A large margin means no other reading of the figure is nearly as good.
rows = []
for i, sid in enumerate(ids):
    v = pick[i]; _, h, l = var[v]; d = diet_of(h)
    ub = np.ones(nv)
    for u, (ii, hh, _) in enumerate(var):
        if ii != i: continue
        dd = diet_of(hh)
        if (abs(dd["fiber"] - d["fiber"]) < 1.0) if (d and dd) else (hh == h): ub[u] = 0
    _, f1 = solve(ub)
    rows.append(dict(sample_id=sid, cost=round(cost[v], 2), margin=round(f1 - f0, 2),
                     inv_simpson_16s=round(sD[i], 2),   inv_simpson_fig=round(BR[h, 0], 3),
                     ruminococcaceae_16s=round(sR[i], 2), ruminococcaceae_fig=round(BR[h, 1], 3),
                     bacteroidaceae_16s=round(sB[i], 2),  bacteroidaceae_fig=round(GB[l, 1], 3),
                     fiber_g_day=round(d["fiber"], 3) if d else ""))

conf = lambda r: r["cost"] <= CONF_COST and r["margin"] >= CONF_MARGIN
sg = [r for r in rows if int(r["sample_id"][4:]) <= 38]
print(f"median |difference|: diversity {np.median([abs(r['inv_simpson_16s'] - r['inv_simpson_fig']) for r in rows]):.2f} units, "
      f"Ruminococcaceae {np.median([abs(r['ruminococcaceae_16s'] - r['ruminococcaceae_fig']) for r in rows]):.2f} pp, "
      f"Bacteroidaceae {np.median([abs(r['bacteroidaceae_16s'] - r['bacteroidaceae_fig']) for r in rows]):.2f} pp")
print(f"shotgun 38: confident {sum(map(conf, sg))}; with fiber {sum(1 for r in sg if r['fiber_g_day'] != '')}")
assert len(sg) == 38 and all(map(conf, sg)), "a shotgun patient is not confidently matched"
# the match quality quoted in the Supplementary Methods is for the 38 shotgun patients
print(f"shotgun 38, median |difference|: diversity {np.median([abs(r['inv_simpson_16s'] - r['inv_simpson_fig']) for r in sg]):.3f} units, "
      f"Ruminococcaceae {np.median([abs(r['ruminococcaceae_16s'] - r['ruminococcaceae_fig']) for r in sg]):.3f} pp, "
      f"Bacteroidaceae {np.median([abs(r['bacteroidaceae_16s'] - r['bacteroidaceae_fig']) for r in sg]):.3f} pp")

# ==================================================================================
# CHECK, AGAINST PANELS THE MATCHING NEVER SAW
# ==================================================================================
# Fig. 1b and 1c plot each patient's diversity coloured by response and by adverse outcome.
# Dots are placed on the matched patients by diversity alone and the colour compared with the
# clinical table. Neither panel enters the matching.

pD = np.array([r["inv_simpson_fig"] for r in rows])
def check(box, colours):
    dots = panel(doc[2], box, colours, (2.4, 3.0), xvals="categorical", yvals=[0, 20, 40, 60, 80])[0]
    d = np.array([v for *_, v in dots])
    off = np.median([d[np.argmin(np.abs(d - x))] - x for x in pD])
    ri, ci = lsa((d[:, None] - pD[None, :] - off) ** 2)
    return {ids[j]: dots[i][0] for i, j in zip(ri, ci)}

b = check(( 80, 225, 160, 295), {"R": (0.97, 0.73, 0.17), "NR": (0.0, 0.62, 0.45)})
c = check((210, 225, 290, 295), {"Ben": (0.2, 0.27, 0.6), "Adv": (0.94, 0.49, 0.18)})
adv = lambda s: "Adv" if clin[s]["response"] == "NR" and clin[s]["irae_severe"] == "yes" else "Ben"
for name, got, truth in [("Fig. 1b response", b, lambda s: clin[s]["response"]),
                         ("Fig. 1c adverse ", c, adv)]:
    have = [s for s in ids if s in clin]
    print(f"{name}: agrees for {sum(got[s] == truth(s) for s in have)} of {len(have)} shotgun patients")

# ==================================================================================
# WRITE
# ==================================================================================

with open(CHAIN, "w", newline="") as fh:
    w = csv.DictWriter(fh, rows[0].keys(), delimiter="\t"); w.writeheader(); w.writerows(rows)
with open(OUT, "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t"); w.writerow(["sample_id", "fiber_g_day"])
    for r in rows:
        if r["fiber_g_day"] != "": w.writerow([r["sample_id"], r["fiber_g_day"]])
