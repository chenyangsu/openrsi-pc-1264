"""Uniform pipeline: site criteria -> duplicates -> serial-correlation grouping -> cluster inclusion ->
per-cluster dispersion (VGP and direction space) -> interval fits -> permutation tests.
Settings follow results/prespec.json; see PRIMARY below and the sensitivity configs in analysis.py.
"""
import os, sys
import numpy as np
import pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pmag
from load_data import load_all, W

PRIMARY = dict(n_min=4, k_min=50, sc=True, N_min=10, cutoff=45.0, windows="D19", dc_min=None,
               exclude_straddle=False, update=False, psv10_merge=False, engbers=None)
# engbers (revision 1, post hoc, in response to review): None, "74_84" or "66_84" = add the qualifying
# non-duplicate Engbers et al. 2024 (MagIC 20507) clusters with median site age in [74, 84) or [66, 84) Ma to POST.
E24_WINDOWS = {"74_84": (74.0, 84.0), "66_84": (66.0, 84.0)}
BUILD_LOG = {}  # cluster -> counts of the last build() (also clusters that fail N_min); revision-1 bookkeeping
INTERVALS = ["CNS", "PRE", "POST", "RECENT"]
COMPARISONS = [("C1", "CNS", "PRE"), ("C2", "CNS", "RECENT"), ("C3", "CNS", "POST")]

_ALL = None


def all_sites():
    global _ALL
    if _ALL is None:
        a = load_all()
        a = a[~(a.source.str.startswith("MagIC") & (a.kind == "DG"))].copy()
        a["flag"] = a["flag"].fillna("")
        _ALL = a
    return _ALL


def assign_interval(source, age, windows, update, engbers=None):
    if source == "PSV10":
        return "RECENT"
    if source == "MagIC20507":
        lo, hi = E24_WINDOWS[engbers]
        return "POST" if lo <= age < hi else None
    if source == "MagIC20193":
        return "CNS" if update else None
    if source == "MagIC20245":
        return "POST" if update else None
    top = 126.0 if windows == "D19" else 121.4
    if 84 <= age <= top:
        return "CNS"
    if top < age <= 198:
        return "PRE"
    if 74 <= age < 84:
        return "POST"
    return None


def psv10_localities(a):
    """Map PSV10 cluster -> merged locality id: same location_alternatives name and single-linkage
    within 5 deg (great-circle) of the cluster mean site positions."""
    p = a[a.source == "PSV10"]
    cm = p.groupby("cluster").agg(name=("name", "first"), lat=("lat", "mean"), lon=("lon", "mean"))
    lab = {c: c for c in cm.index}
    for nm, g in cm.groupby("name"):
        cs = list(g.index)
        x = pmag.ll2xyz(g.lat.values, g.lon.values)
        parent = list(range(len(cs)))

        def f(i):
            while parent[i] != i:
                i = parent[i]
            return i
        for i in range(len(cs)):
            for j in range(i + 1, len(cs)):
                if pmag.angle(x[i], x[j]) <= 5.0:
                    parent[f(i)] = f(j)
        for i, c in enumerate(cs):
            lab[c] = "PSV10loc-" + nm + "-" + cs[f(i)]
    return lab


_E24_DUP = None


def engbers_duplicates():
    """Engbers et al. 2024 (MagIC 20507) clusters that duplicate data already in the analysis (revision 1, post hoc).
    Same study as a D19 data set: a DOI of the cluster citation equals a D19 Table S1 reference and the median site
    positions lie within 2 deg. Same sites as Lhuillier et al. 2024/2025 (MagIC 20193/20245 flows): at least half of
    the cluster's sites lie within 0.2 deg of, and have a direction within 6 deg of, one of those flows.
    Returns dict cluster -> reason."""
    global _E24_DUP
    if _E24_DUP is not None:
        return _E24_DUP
    a = all_sites()
    e = a[a.source == "MagIC20507"]; d = a[a.source == "D19"]
    lh = a[a.source.isin(["MagIC20193", "MagIC20245"]) & (a.kind == "flow")]
    dpos = {c: pmag.xyz2ll(pmag.ll2xyz(g.lat.values, g.lon.values).sum(0)) for c, g in d.groupby("cluster")}
    dref = d.groupby("cluster").ref.agg(lambda x: set(x.astype(str).str.lower()))
    lx = pmag.ll2xyz(lh.lat.values, lh.lon.values); ld = pmag.dir2xyz(lh.dec.values, lh.inc.values)
    out = {}
    for c, g in e.groupby("cluster", sort=False):
        dois = [x.strip().lower() for x in g.ref.iloc[0].split(" : ") if x.strip().startswith("10.")]
        ex = pmag.ll2xyz(g.lat.values, g.lon.values); ep = pmag.xyz2ll(ex.sum(0))
        for ds, refs in dref.items():
            if set(dois) & refs:
                sep = float(pmag.angle(pmag.ll2xyz(*ep), pmag.ll2xyz(*dpos[ds])))
                if sep <= 2.0:
                    out[c] = f"same study as D19 {ds} (citation {sorted(set(dois) & refs)[0]}; median site positions {sep} deg apart)"
        if c in out:
            continue
        hit = np.array([bool(np.any((pmag.angle(lx, ex[i]) <= 0.2) & (pmag.angle(ld, pmag.dir2xyz(r.dec, r.inc)) <= 6.0)))
                        for i, r in enumerate(g.itertuples())])
        if hit.mean() >= 0.5:
            srcs = sorted(set(lh.source))
            out[c] = (f"same sites as Lhuillier et al. flows ({', '.join(srcs)}): {int(hit.sum())}/{len(hit)} sites within "
                      f"0.2 deg and 6 deg of a flow")
    _E24_DUP = out
    return out


def build(cfg):
    BUILD_LOG.clear()
    a = all_sites()
    if cfg.get("cb04_lon") is None:  # revision 1: flagged PSV10 rows (site 1777, CB04) excluded
        a = a[a.flag == ""]
    else:  # revision 1 sensitivity S18: CB04 kept at the inferred longitude
        a = a.copy(); a.loc[a.flag == "CB04_lon_unverified", "lon"] = float(cfg["cb04_lon"])
    drop = ([] if cfg["update"] else ["MagIC20193", "MagIC20245"]) + ([] if cfg.get("engbers") else ["MagIC20507"])
    a = a[~a.source.isin(drop)]
    if cfg.get("engbers"):
        a = a[~a.cluster.isin(engbers_duplicates())]
    m = (a.n >= cfg["n_min"]) & (a.k.fillna(-1) >= cfg["k_min"]) & np.isfinite(a.dec) & np.isfinite(a.inc)
    if cfg["dc_min"] is not None:
        m &= ~((a.source == "D19") & (a.dc < cfg["dc_min"]))
    a = a[m].copy()
    key = a[["lat", "lon", "dec", "inc", "k", "n"]].round(2).astype(str).agg("|".join, axis=1)
    a = a[~pd.Series(key.values, index=a.index).groupby(a.cluster.values).transform(lambda s: s.duplicated()).values]
    if cfg["psv10_merge"]:
        lab = psv10_localities(all_sites()[all_sites().flag == ""])
        a.loc[a.source == "PSV10", "cluster"] = a.loc[a.source == "PSV10", "cluster"].map(lab)
    if cfg["exclude_straddle"]:
        r = all_sites()[all_sites().source == "D19"].groupby("cluster").agg(lo=("age_low", "min"), hi=("age_high", "max"))
        top = 126.0 if cfg["windows"] == "D19" else 121.4
        bad = r[((r.lo < 84) & (r.hi > 84)) | ((r.lo < top) & (r.hi > top))].index
        a = a[~a.cluster.isin(bad)]
    entries, meta = {}, []
    for c, g in a.groupby("cluster", sort=False):
        g = g.sort_values("order")
        src = g.source.iloc[0]
        iv = assign_interval(src, float(np.median(g.age)), cfg["windows"], cfg["update"], cfg.get("engbers"))
        if iv is None:
            continue
        g = g[["lat", "lon", "dec", "inc", "k", "n", "site"]].reset_index(drop=True)
        n_sites = len(g)
        if cfg["sc"] and len(g) > 1:
            lab = pmag.sc_group(g.dec.values, g.inc.values, g.k.values, g.n.values, 0.05)
            g = pmag.merge_groups(g, lab)
        BUILD_LOG[c] = dict(interval=iv, n_sites=n_sites, n_entries=len(g), included=len(g) >= cfg["N_min"])
        if len(g) < cfg["N_min"]:
            continue
        entries[c] = g
        meta.append(dict(cluster=c, interval=iv, source=src, name=a[a.cluster == c].name.iloc[0],
                         age=float(np.median(a[a.cluster == c].age)), n_sites=n_sites, n_entries=len(g)))
    return entries, pd.DataFrame(meta).set_index("cluster")


class Prep:
    """Precomputed unit vectors for one cluster (fast stats and site-level bootstrap)."""

    def __init__(self, g):
        self.slat = g.lat.values.astype(float); self.slon = g.lon.values.astype(float)
        self.k = g.k.values.astype(float); self.n = g.n.values.astype(float)
        plat, plon = pmag.vgp(self.slat, self.slon, g.dec.values, g.inc.values)
        v = pmag.ll2xyz(plat, plon)
        self.v = pmag.align(v, pmag.principal_axis(v))
        d = pmag.dir2xyz(g.dec.values, g.inc.values)
        self.d = pmag.align(d, pmag.principal_axis(d))
        self.s = pmag.ll2xyz(self.slat, self.slon)
        self.N = len(g)

    def stats(self, idx, cutoff):
        v = self.v[idx]
        keep, A = pmag.iter_cutoff(v, cutoff)
        v = v[keep]; j = idx[keep]; N = len(v)
        m, _ = pmag.fisher_mean(v)
        dl = pmag.angle(v, m)
        S2 = np.sum(dl ** 2) / (N - 1)
        lam_site = 90.0 - pmag.angle(self.s[j], m)
        Kw = pmag.cox_K(self.k[j], lam_site)
        Sb2 = S2 - np.mean((81.0 ** 2 / Kw) / self.n[j])
        sm, _ = pmag.fisher_mean(self.s[idx])
        lam = 90.0 - pmag.angle(sm, m)
        d = self.d[j]
        dm, _ = pmag.fisher_mean(d)
        s2 = np.sum(pmag.angle(d, dm) ** 2) / (N - 1)
        sb2 = s2 - np.mean((81.0 ** 2 / self.k[j]) / self.n[j])
        I = abs(pmag.xyz2dir(dm)[1])
        lam_inc = np.degrees(np.arctan(0.5 * np.tan(np.radians(I))))
        return (N, np.sqrt(S2), np.sqrt(max(Sb2, 0.0)), abs(lam), np.sqrt(s2), np.sqrt(max(sb2, 0.0)), lam_inc,
                float(Sb2 < 0))


STAT_COLS = ["N", "S", "Sb", "lam", "s", "sb", "lam_inc", "neg"]


def cluster_table(entries, meta, cutoff):
    rows = []
    preps = {}
    for c, g in entries.items():
        p = Prep(g); preps[c] = p
        rows.append(dict(zip(STAT_COLS, p.stats(np.arange(p.N), cutoff)), cluster=c))
    ct = pd.DataFrame(rows).set_index("cluster").join(meta)
    return ct, preps


def site_bootstrap(preps, cutoff, B, rng):
    """B site-level resamples per cluster -> dict cluster -> array (B, len(STAT_COLS))."""
    out = {}
    for c, p in preps.items():
        arr = np.empty((B, len(STAT_COLS)))
        for b in range(B):
            arr[b] = p.stats(rng.integers(0, p.N, p.N), cutoff)
        out[c] = arr
    return out


# ---------------- fits and tests ----------------

def fit_interval(ct):
    a, b, rss = pmag.fitG(ct.lam.values, ct.Sb.values)
    s0, _ = pmag.fitA(ct.lam_inc.values, ct.sb.values)
    c, _ = pmag.fitLin(ct.lam_inc.values, ct.sb.values)
    return dict(n=len(ct), a=a, b=b, rms=float(np.sqrt(rss / len(ct))), s0=s0, c0=float(c[0]), c1=float(c[1]))


class GridE:
    """Per-cluster squared-error surfaces on a fixed (a, b) grid; SS(subset) = M @ E."""

    def __init__(self, lam, S, w=None, da=0.1, db=0.002, a_max=30.0, b_max=0.6):
        self.av = np.arange(0, a_max + 1e-9, da); self.bv = np.arange(0, b_max + 1e-9, db)
        A, B = np.meshgrid(self.av, self.bv, indexing="ij")
        self.A = A.ravel(); self.B = B.ravel()
        g = np.sqrt(self.A[None, :] ** 2 + (self.B[None, :] * np.abs(lam)[:, None]) ** 2)
        w = np.ones(len(S)) if w is None else np.asarray(w, float)
        self.E = w[:, None] * (np.asarray(S)[:, None] - g) ** 2
        self.tot = self.E.sum(0)


def lin_rss(M, x, y):
    """RSS of y = c0 + c1 x for each row-subset of M (P, n). Returns rss, slope, intercept arrays."""
    cnt = M.sum(1); sx = M @ x; sy = M @ y; sxx = M @ (x * x); sxy = M @ (x * y); syy = M @ (y * y)
    Sxx = sxx - sx ** 2 / cnt; Sxy = sxy - sx * sy / cnt; Syy = syy - sy ** 2 / cnt
    c1 = Sxy / Sxx; rss = Syy - Sxy ** 2 / Sxx
    return rss, c1, (sy - c1 * sx) / cnt


def comparison_test(ctA, ctB, lam_ref, P, rng, w=None, chunk=250):
    """Permutation tests (cluster labels) for intervals A vs B. Returns dict of statistics and p-values."""
    lam = np.r_[ctA.lam.values, ctB.lam.values]; S = np.r_[ctA.Sb.values, ctB.Sb.values]
    x = np.r_[ctA.lam_inc.values, ctB.lam_inc.values]; y = np.r_[ctA.sb.values, ctB.sb.values]
    nA, n = len(ctA), len(lam)
    G = GridE(lam, S, w)

    def stats_for(M):
        ssA = M @ G.E; ssB = G.tot[None, :] - ssA
        jA = ssA.argmin(1); jB = ssB.argmin(1)
        rA = ssA[np.arange(len(M)), jA]; rB = ssB[np.arange(len(M)), jB]; rP = G.tot.min()
        F = ((rP - rA - rB) / 2.0) / ((rA + rB) / (n - 4))
        SA = np.sqrt(G.A[jA] ** 2 + (G.B[jA] * lam_ref) ** 2); SB = np.sqrt(G.A[jB] ** 2 + (G.B[jB] * lam_ref) ** 2)
        lrA, _, _ = lin_rss(M, x, y); lrB, _, _ = lin_rss(1 - M, x, y)
        lrP, _, _ = lin_rss(np.ones((1, n)), x, y)
        Fd = ((lrP - lrA - lrB) / 2.0) / ((lrA + lrB) / (n - 4))
        return F, SA - SB, Fd, G.A[jA], G.B[jA], G.A[jB], G.B[jB]

    M0 = np.zeros((1, n)); M0[0, :nA] = 1
    F0, D0, Fd0, aA, bA, aB, bB = [v[0] for v in stats_for(M0)]
    cF = cD = cFd = 0
    done = 0
    while done < P:
        m = min(chunk, P - done)
        M = np.zeros((m, n))
        for i in range(m):
            M[i, rng.permutation(n)[:nA]] = 1
        F, D, Fd = stats_for(M)[:3]
        cF += np.sum(F >= F0 - 1e-12); cD += np.sum(np.abs(D) >= abs(D0) - 1e-12); cFd += np.sum(Fd >= Fd0 - 1e-12)
        done += m
    edge = bool(max(aA, aB) >= G.av[-1] - 1e-9 or max(bA, bB) >= G.bv[-1] - 1e-9)
    return dict(nA=nA, nB=n - nA, F_joint=float(F0), p_joint=(1 + cF) / (1 + P), dS_ref_grid=float(D0),
                p_ref=(1 + cD) / (1 + P), F_dir=float(Fd0), p_dir=(1 + cFd) / (1 + P), grid_edge=edge,
                grid_fit=dict(aA=float(aA), bA=float(bA), aB=float(aB), bB=float(bB)))


def all_tests(ct, lam_ref, P, rng, w=None):
    out = {}
    for name, A, B in COMPARISONS:
        cA, cB = ct[ct.interval == A], ct[ct.interval == B]
        if len(cA) < 3 or len(cB) < 3:
            out[name] = None; continue
        ww = None if w is None else np.r_[w[cA.index].values, w[cB.index].values]
        out[name] = comparison_test(cA, cB, lam_ref, P, rng, ww)
    pv = [out[c][k] for c, _, _ in COMPARISONS if out[c] for k in ("p_joint", "p_ref")]
    hv = pmag.holm(pv) if pv else []
    pd_ = [out[c]["p_dir"] for c, _, _ in COMPARISONS if out[c]]
    hd = pmag.holm(pd_) if pd_ else []
    i = j = 0
    for c, _, _ in COMPARISONS:
        if out[c]:
            out[c]["p_joint_holm"], out[c]["p_ref_holm"] = float(hv[i]), float(hv[i + 1]); i += 2
            out[c]["p_dir_holm"] = float(hd[j]); j += 1
            vg = min(out[c]["p_joint_holm"], out[c]["p_ref_holm"]) < 0.05
            out[c]["decision"] = ("distinct S(lambda) (VGP and direction space)" if vg and out[c]["p_dir_holm"] < 0.05
                                  else "VGP-space rejection not confirmed in direction space" if vg
                                  else "no detectable difference")
    return out
