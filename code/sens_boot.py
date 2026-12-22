"""Cluster-level (one-stage) bootstrap CIs of Delta S(lambda_ref) for each sensitivity configuration,
from the per-cluster tables written by analysis.py stage sens (work/clusters_S*.csv). Descriptive only.
Writes results/raw_sens_boot.json.
"""
import glob, json, os, sys
import numpy as np
import pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pmag
import pipeline as pl
from load_data import W

main = json.load(open(os.path.join(W, "results", "raw_main.json")))
lam_ref = main["lam_ref"]
B = 2000
out = {}
files = [("primary", os.path.join(W, "results", "clusters_primary.csv"))] + \
        [(os.path.basename(f)[9:-4], f) for f in sorted(glob.glob(os.path.join(W, "work", "clusters_S*.csv")))]
for tag, f in files:
    ct = pd.read_csv(f, index_col=0)
    rng = np.random.default_rng(31)
    res = {}
    for name, A, Bv in pl.COMPARISONS:
        cA, cB = ct[ct.interval == A], ct[ct.interval == Bv]
        if len(cA) < 3 or len(cB) < 3:
            continue
        d = np.empty(B)
        for b in range(B):
            ja = rng.integers(0, len(cA), len(cA)); jb = rng.integers(0, len(cB), len(cB))
            fa = pmag.fitG(cA.lam.values[ja], cA.Sb.values[ja]); fb = pmag.fitG(cB.lam.values[jb], cB.Sb.values[jb])
            d[b] = pmag.modelG(lam_ref, fa[0], fa[1]) - pmag.modelG(lam_ref, fb[0], fb[1])
        fa = pmag.fitG(cA.lam.values, cA.Sb.values); fb = pmag.fitG(cB.lam.values, cB.Sb.values)
        res[name] = dict(nA=len(cA), nB=len(cB), dS_ref=float(pmag.modelG(lam_ref, *fa[:2]) - pmag.modelG(lam_ref, *fb[:2])),
                         ci95_cluster_boot=[float(np.percentile(d, 2.5)), float(np.percentile(d, 97.5))])
    out[tag] = res
    print(tag, {k: (v["nA"], v["nB"], round(v["dS_ref"], 2), [round(x, 2) for x in v["ci95_cluster_boot"]]) for k, v in res.items()}, flush=True)
json.dump(out, open(os.path.join(W, "results", "raw_sens_boot.json"), "w"), indent=1)
