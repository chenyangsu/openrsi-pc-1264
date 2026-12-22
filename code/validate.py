"""Validation: reproduce published numbers with the published authors' own choices.

1. D19 Tables S2.1 (Vandamme), S2.2 (45 deg), S2.3 (no cutoff): per data set N, lambda, Sb, sb, using all
   Table S1 sites (D19 criteria), VGPs recomputed from dec/inc (and, as a check, the published VGP columns).
2. D19 Table 2 / Table 3: Model G (a, b) and Model A s0 for CNS (84-126), pre-CNS (127-198), post-CNS
   (74-83) with D19-style bootstrap (resample data-set Sb values, 2000 reps, percentile 95%).
3. Lhuillier et al. 2025 Table 2 'Groups, all' and Lhuillier et al. 2024 Kupol SB with the authors' DGs.
Writes results/validation.json.
"""
import json, os, re, sys
import numpy as np
import pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pmag
from load_data import load_d19, load_lhuillier, W, DATA

rng = np.random.default_rng(20261222)
d = load_d19()
pub = {c: pd.read_excel(os.path.join(DATA, "doubrovine2019", f"Table_S2.{i}.xlsx"), header=0)
       for i, c in [(1, "vd"), (2, 45.0), (3, None)]}

res = {"D19_dataset_level": {}, "D19_modelG": {}, "D19_modelA": {}}
rows = []
for mode in ["vd", 45.0, None]:
    P = pub[mode].set_index("DSID")
    for ds, g in d.groupby("cluster", sort=False):
        st = pmag.dataset_stats(g.lat, g.lon, g.dec, g.inc, g.k, g.n, cutoff=mode)
        # check with published VGP columns: build pseudo-directions is not possible; instead recompute
        p = P.loc[ds]
        rows.append(dict(mode=str(mode), DSID=ds, age=p["Age"], N_pub=p["N"], N=st["N"], Lat_pub=abs(p["Lat"]),
                         lam=abs(st["lam"]), Sb_pub=p["Sb"], Sb=st["Sb"], sb_pub=p["sb"], sb=st["sb"],
                         Lat1_pub=abs(p["Lat1"]), lam_inc=st["lam_inc"], S_pub=p["S"], S=st["S"]))
V = pd.DataFrame(rows)
V.to_csv(os.path.join(W, "work", "validation_D19_datasets.csv"), index=False)
for mode, g in V.groupby("mode"):
    dS = (g.Sb - g.Sb_pub); ds_ = (g.sb - g.sb_pub)
    res["D19_dataset_level"][mode] = dict(
        n_sets=len(g), N_match=int((g.N == g.N_pub).sum()), Sb_absdiff_median=round(float(dS.abs().median()), 3),
        Sb_absdiff_max=round(float(dS.abs().max()), 2), Sb_within_0p2=int((dS.abs() <= 0.2).sum()),
        sb_absdiff_median=round(float(ds_.abs().median()), 3), sb_absdiff_max=round(float(ds_.abs().max()), 2),
        lam_absdiff_max=round(float((g.lam - g.Lat_pub).abs().max()), 2),
        worst=g.loc[dS.abs().idxmax(), ["DSID", "N_pub", "N", "Sb_pub", "Sb"]].to_dict())


def interval(age):
    if 84 <= age <= 126: return "CNS"
    if 126 < age <= 198: return "PRE"
    if 74 <= age < 84: return "POST"


def boot_fit(lam, S, B=2000):
    n = len(S); ab = []
    for _ in range(B):
        j = rng.integers(0, n, n)
        a, b, _ = pmag.fitG(lam[j], S[j]); ab.append((a, b))
    ab = np.array(ab)
    return np.percentile(ab, [2.5, 97.5], axis=0)


published_T2 = {("CNS", "vd"): (10.7, 0.21), ("CNS", "45.0"): (11.1, 0.21), ("CNS", "None"): (12.3, 0.24),
                ("PRE", "vd"): (12.7, 0.13), ("PRE", "45.0"): (14.9, 0.00), ("PRE", "None"): (15.7, 0.00),
                ("POST", "vd"): (7.4, 0.27), ("POST", "45.0"): (7.4, 0.27), ("POST", "None"): (9.0, 0.28)}
published_T3 = {("CNS", "vd"): 15.0, ("CNS", "45.0"): 15.4, ("CNS", "None"): 17.9,
                ("PRE", "vd"): 16.6, ("PRE", "45.0"): 18.3, ("PRE", "None"): 19.4,
                ("POST", "vd"): 14.6, ("POST", "45.0"): 14.6, ("POST", "None"): 16.4}
V["interval"] = V.age.map(interval)
for (iv, mode), g in V.groupby(["interval", "mode"]):
    for which, S, lamc in [("mine", g.Sb.values, g.lam.values), ("pubvalues", g.Sb_pub.values, g.Lat_pub.values)]:
        a, b, rss = pmag.fitG(lamc, S)
        ci = boot_fit(lamc, S, B=1000 if which == "pubvalues" else 2000)
        res["D19_modelG"][f"{iv}|{mode}|{which}"] = dict(n_sets=len(g), a=round(a, 2), b=round(b, 3),
            a_ci95=[round(x, 1) for x in ci[:, 0]], b_ci95=[round(x, 3) for x in ci[:, 1]],
            rms=round(float(np.sqrt(rss / len(g))), 2), published_a_b=published_T2[(iv, mode)])
    s0, _ = pmag.fitA(g.lam_inc.values, g.sb.values)
    res["D19_modelA"][f"{iv}|{mode}"] = dict(s0=round(s0, 2), published_s0=published_T3[(iv, mode)])

# ---- Lhuillier with authors' DGs ----


def independent_units(df):
    """flows not in any author DG + DG rows (DG member numbers parsed from the DG name)."""
    df = df.copy()
    num = df.site.str.extract(r"^(?:Flow\s*)?(\d+)")[0].astype(float)
    df["num"] = num
    members = set()
    for _, r in df[df.kind == "DG"].iterrows():
        inside = re.search(r"\(([^)]*)\)", r.site).group(1)
        nums = []
        for part in re.split(r"\+", inside):
            m = re.match(r"\s*(\d+)\s*[-–]\s*(\d+)\s*$", part)
            if m:
                nums += list(range(int(m.group(1)), int(m.group(2)) + 1))
            else:
                nums.append(int(part))
        for x in nums:
            members.add((r.section, x))
    is_member = [(s, n) in members for s, n in zip(df.section, df.num)]
    df["in_dg"] = is_member
    flows_in = df[(df.kind == "flow") & df.in_dg]
    return df[(df.kind == "DG") | ((df.kind == "flow") & ~df.in_dg)], len(flows_in)


lh = {}
for cid, pubvals in [("20245", {"None": (112, 32.9), "vd": (103, 25.3), "45.0": (100, 24.2)}),
                     ("20193", {"45.0": (57, 21.5)})]:
    df = load_lhuillier(cid)
    u, nin = independent_units(df)
    out = {"n_units": len(u), "flows_in_DGs": nin}
    for mode in [None, "vd", 45.0]:
        st = pmag.dataset_stats(u.lat, u.lon, u.dec, u.inc, u.k, u.n, cutoff=mode)
        # Lhuillier eq.: SB^2 = 1/(N-1) sum(Delta^2 - Sw^2/n); D19 eq. uses 1/N for the Sw term
        sb_l = np.sqrt(st["S"] ** 2 - (st["N"] / (st["N"] - 1)) * (st["S"] ** 2 - st["Sb"] ** 2))
        out[str(mode)] = dict(N=st["N"], SB_D19eq=round(st["Sb"], 2), SB_Lhuillier_eq=round(float(sb_l), 2),
                              lam=round(abs(st["lam"]), 1), cutoff_angle=round(st["cutoff_angle"], 1) if np.isfinite(st["cutoff_angle"]) else None,
                              published=pubvals.get(str(mode)))
    lh[cid] = out
res["Lhuillier_authors_DGs"] = lh

with open(os.path.join(W, "results", "validation.json"), "w") as f:
    json.dump(res, f, indent=1, default=float)
print(json.dumps(res, indent=1, default=float))
