"""Pre-specified analysis (results/prespec.json). Stages: main | controls | sens | power | explore.
Usage: python -I code/analysis.py <stage> [...]. Writes results/raw_<stage>.json and CSV tables in results/.
"""
import json, os, sys, time
import numpy as np
import pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pmag
import pipeline as pl
from load_data import W

R = os.path.join(W, "results")
B_BOOT = 2000
P_MAIN = 10000


def dump(name, obj):
    with open(os.path.join(R, f"raw_{name}.json"), "w") as f:
        json.dump(obj, f, indent=1, default=lambda o: o.item() if hasattr(o, "item") else str(o))


def primary():
    e, meta = pl.build(pl.PRIMARY)
    ct, preps = pl.cluster_table(e, meta, pl.PRIMARY["cutoff"])
    lam_ref = float(np.median(ct[ct.interval == "CNS"].lam))
    return e, meta, ct, preps, lam_ref


def boot_cache(preps, cutoff, tag):
    f = os.path.join(W, "work", f"siteboot_{tag}.npz")
    if os.path.exists(f):
        z = np.load(f, allow_pickle=True)
        return {k: z[k] for k in z.files}
    sb = pl.site_bootstrap(preps, cutoff, B_BOOT, np.random.default_rng(11))
    np.savez(f, **sb)
    return sb


def interval_boot(ct, sb, lam_ref, B, rng, two_stage=True):
    """Bootstrap replicates of per-interval fits. Returns dict interval -> array (B, 6): a, b, S_ref, s0, c0, c1."""
    out = {iv: np.empty((B, 6)) for iv in pl.INTERVALS}
    ci = {c: i for i, c in enumerate(pl.STAT_COLS)}
    for iv in pl.INTERVALS:
        sub = ct[ct.interval == iv]
        names = list(sub.index); n = len(names)
        if n < 3:
            out[iv][:] = np.nan; continue
        obs = sub[["lam", "Sb", "lam_inc", "sb"]].values
        for b in range(B):
            j = rng.integers(0, n, n)
            if two_stage:
                rows = np.array([sb[names[t]][rng.integers(0, B_BOOT)] for t in j])
                lam, S, li, s = rows[:, ci["lam"]], rows[:, ci["Sb"]], rows[:, ci["lam_inc"]], rows[:, ci["sb"]]
            else:
                lam, S, li, s = obs[j, 0], obs[j, 1], obs[j, 2], obs[j, 3]
            a, bb, _ = pmag.fitG(lam, S)
            s0, _ = pmag.fitA(li, s)
            if np.ptp(li) > 0:
                c, _ = pmag.fitLin(li, s)
            else:
                c = [np.nan, np.nan]
            out[iv][b] = (a, bb, pmag.modelG(lam_ref, a, bb), s0, c[0], c[1])
    return out


def pct(x):
    x = x[np.isfinite(x)]
    return [float(np.percentile(x, 2.5)), float(np.percentile(x, 97.5))]


def stage_main():
    t0 = time.time()
    e, meta, ct, preps, lam_ref = primary()
    ct.to_csv(os.path.join(R, "clusters_primary.csv"))
    sb = boot_cache(preps, pl.PRIMARY["cutoff"], "primary")
    sig = pd.Series({c: float(np.std(sb[c][:, pl.STAT_COLS.index("Sb")], ddof=1)) for c in ct.index})
    sig_d = pd.Series({c: float(np.std(sb[c][:, pl.STAT_COLS.index("sb")], ddof=1)) for c in ct.index})
    ct["sd_Sb_siteboot"] = sig; ct["sd_sb_siteboot"] = sig_d
    for c in ct.index:
        ct.loc[c, "Sb_lo"], ct.loc[c, "Sb_hi"] = np.percentile(sb[c][:, pl.STAT_COLS.index("Sb")], [2.5, 97.5])
        ct.loc[c, "sb_lo"], ct.loc[c, "sb_hi"] = np.percentile(sb[c][:, pl.STAT_COLS.index("sb")], [2.5, 97.5])
    ct.to_csv(os.path.join(R, "clusters_primary.csv"))
    fits = {iv: pl.fit_interval(ct[ct.interval == iv]) for iv in pl.INTERVALS}
    for iv in fits:
        fits[iv]["S_ref"] = float(pmag.modelG(lam_ref, fits[iv]["a"], fits[iv]["b"]))
        sub = ct[ct.interval == iv]
        fits[iv].update(n_sites=int(sub.n_sites.sum()), n_entries_after_sc=int(sub.n_entries.sum()),
                        N_after_cutoff=int(sub.N.sum()), lam_range=[float(sub.lam.min()), float(sub.lam.max())],
                        lam_median=float(sub.lam.median()), n_clusters_N_lt_25=int((sub.N < 25).sum()),
                        n_neg_Sb=int(sub.neg.sum()))
    rng = np.random.default_rng(20261222)
    boots = {}
    for two in (True, False):
        bt = interval_boot(ct, sb, lam_ref, B_BOOT, rng, two_stage=two)
        tag = "two_stage" if two else "cluster_only"
        boots[tag] = bt
        for iv in pl.INTERVALS:
            for k, col in zip(["a", "b", "S_ref", "s0", "c0", "c1"], range(6)):
                fits[iv][f"{k}_ci95_{tag}"] = pct(bt[iv][:, col])
        for name, A, Bv in pl.COMPARISONS:
            for k, col in zip(["a", "b", "S_ref", "s0", "c1"], [0, 1, 2, 3, 5]):
                d = bt[A][:, col] - bt[Bv][:, col]
                fits.setdefault("diff", {}).setdefault(name, {})[f"d{k}_ci95_{tag}"] = pct(d)
    for name, A, Bv in pl.COMPARISONS:
        dd = fits["diff"][name]
        for k in ["a", "b", "S_ref", "s0", "c1"]:
            dd[f"d{k}"] = fits[A][k] - fits[Bv][k]
    np.savez(os.path.join(W, "work", "intervalboot_primary.npz"),
             **{f"{t}_{iv}": boots[t][iv] for t in boots for iv in pl.INTERVALS})
    tests = pl.all_tests(ct, lam_ref, P_MAIN, np.random.default_rng(1))
    dump("main", dict(lam_ref=lam_ref, fits=fits, tests=tests, n_perm=P_MAIN, B=B_BOOT,
                      runtime_s=time.time() - t0))
    print(json.dumps(dict(lam_ref=lam_ref, tests=tests), indent=1, default=float))


def stage_controls():
    e, meta, ct, preps, lam_ref = primary()
    rec = ct[ct.interval == "RECENT"]; nC = int((ct.interval == "CNS").sum())
    rng = np.random.default_rng(7)
    res = {}
    rej = []
    for i in range(500):
        perm = rng.permutation(len(rec))
        A, B = rec.iloc[perm[:nC]], rec.iloc[perm[nC:]]
        r = pl.comparison_test(A, B, lam_ref, 999, rng)
        rej.append([r["p_joint"], r["p_ref"], r["p_dir"]])
    rej = np.array(rej)
    res["NC1_random_split"] = dict(
        n_splits=500, n_perm=999, sizes=[nC, len(rec) - nC],
        reject_rate=dict(zip(["T_joint", "T_ref", "T_dir"], (rej < 0.05).mean(0).tolist())),
        reject_rate_any_of_joint_ref=float(((rej[:, 0] < 0.05) | (rej[:, 1] < 0.05)).mean()))
    cns_lam = ct[ct.interval == "CNS"].lam.values
    rej2 = []; dS = []
    for i in range(200):
        avail = list(range(len(rec))); pick = []
        jit = rec.lam.values + rng.normal(0, 0.5, len(rec))
        for L in rng.permutation(cns_lam):
            j = min(avail, key=lambda t: abs(jit[t] - L)); pick.append(j); avail.remove(j)
        A, B = rec.iloc[pick], rec.iloc[avail]
        r = pl.comparison_test(A, B, lam_ref, 999, rng)
        rej2.append([r["p_joint"], r["p_ref"], r["p_dir"]]); dS.append(r["dS_ref_grid"])
    rej2 = np.array(rej2)
    res["NC2_latitude_matched"] = dict(n_draws=200, n_perm=999,
                                       matched_lam_median=float(np.median(rec.iloc[pick].lam)), cns_lam_median=float(np.median(cns_lam)),
                                       reject_rate=dict(zip(["T_joint", "T_ref", "T_dir"], (rej2 < 0.05).mean(0).tolist())),
                                       dS_ref_mean=float(np.mean(dS)), dS_ref_sd=float(np.std(dS)))
    dump("controls", res)
    print(json.dumps(res, indent=1))


SENS = {
    "S1_vandamme": dict(cutoff="vd"), "S2_no_cutoff": dict(cutoff=None), "S3_no_sc": dict(sc=False),
    "S4_n5k50": dict(n_min=5), "S5_D19_criteria": dict(n_min=3, k_min=0, sc=False, N_min=9),
    "S6_N25": dict(N_min=25), "S7_GTS2020": dict(windows="GTS2020"), "S8_no_straddle": dict(exclude_straddle=True),
    "S9_DC4": dict(dc_min=4), "S10_update": dict(update=True), "S11_psv10_localities": dict(psv10_merge=True),
    # revision 1 (post hoc, in response to review): Engbers et al. 2024 (MagIC 20507) post-CNS studies added to POST
    "S15_E24_74_84": dict(engbers="74_84"), "S16_E24_66_84": dict(engbers="66_84"),
    "S17_update_E24_66_84": dict(update=True, engbers="66_84"),
    # revision 1 (post hoc): PSV10 site 1777 (CB04) kept at its inferred longitude (excluded in all other configurations)
    "S18_CB04_lon_inferred": dict(cb04_lon=255.354),
}
POSTHOC = {"S15_E24_74_84", "S16_E24_66_84", "S17_update_E24_66_84", "S18_CB04_lon_inferred"}
# revision 1 (post hoc, in response to review): more permutations where the Holm p-values were borderline
P_SENS = {"S10_update": 1000000, "S17_update_E24_66_84": 1000000}


def summarize(ct, tests, lam_ref):
    fits = {}
    for iv in pl.INTERVALS:
        sub = ct[ct.interval == iv]
        if len(sub) >= 3:
            f = pl.fit_interval(sub); f["S_ref"] = float(pmag.modelG(lam_ref, f["a"], f["b"]))
            fits[iv] = f
        else:
            fits[iv] = dict(n=len(sub))
    d = {}
    for name, A, B in pl.COMPARISONS:
        if "a" in fits[A] and "a" in fits[B]:
            d[name] = dict(dS_ref=fits[A]["S_ref"] - fits[B]["S_ref"], da=fits[A]["a"] - fits[B]["a"],
                           db=fits[A]["b"] - fits[B]["b"], ds0=fits[A]["s0"] - fits[B]["s0"])
    return dict(fits=fits, diffs=d, tests=tests)


def stage_sens():
    e, meta, ct0, preps0, lam_ref = primary()
    out = {}
    for k, ch in SENS.items():
        cfg = dict(pl.PRIMARY); cfg.update(ch)
        e, meta = pl.build(cfg)
        log = dict(pl.BUILD_LOG)
        ct, _ = pl.cluster_table(e, meta, cfg["cutoff"])
        ct.to_csv(os.path.join(W, "work", f"clusters_{k}.csv"))
        P = P_SENS.get(k, P_MAIN)
        out[k] = summarize(ct, pl.all_tests(ct, lam_ref, P, np.random.default_rng(2)), lam_ref)
        out[k]["n_perm"] = P
        if k in POSTHOC:
            out[k]["posthoc"] = "revision 1, post hoc, in response to review"
        if cfg.get("engbers"):
            dup = pl.engbers_duplicates()
            out[k]["E24_clusters"] = {c: dict(v, added=bool(v["included"])) for c, v in log.items() if c.startswith("E24-")}
            out[k]["E24_duplicates_excluded"] = dup
        print(k, {c: (v["n"] if v else None) for c, v in out[k]["fits"].items()},
              {c: (round(t["p_joint"], 4), round(t["p_ref"], 4), round(t["p_dir"], 4)) for c, t in out[k]["tests"].items() if t})
    # S12 weighted LS
    sb = boot_cache(preps0, pl.PRIMARY["cutoff"], "primary")
    sig2 = pd.Series({c: float(np.var(sb[c][:, pl.STAT_COLS.index("Sb")], ddof=1)) for c in ct0.index})
    w = {}
    for name, A, B in pl.COMPARISONS:
        sub = ct0[ct0.interval.isin([A, B])]
        a, b, rss = pmag.fitG(sub.lam.values, sub.Sb.values)
        tau2 = max(0.0, rss / (len(sub) - 2) - float(sig2[sub.index].mean()))
        w[name] = (1.0 / (sig2[sub.index] + tau2), tau2)
    t12 = {}
    for name, A, B in pl.COMPARISONS:
        cA, cB = ct0[ct0.interval == A], ct0[ct0.interval == B]
        ww = w[name][0]
        t12[name] = pl.comparison_test(cA, cB, lam_ref, P_MAIN, np.random.default_rng(3),
                                       np.r_[ww[cA.index].values, ww[cB.index].values])
        t12[name]["tau2"] = w[name][1]
        aA, bA, _ = pmag.fitG(cA.lam.values, cA.Sb.values, ww[cA.index].values)
        aB, bB, _ = pmag.fitG(cB.lam.values, cB.Sb.values, ww[cB.index].values)
        t12[name]["weighted_fit"] = dict(aA=aA, bA=bA, aB=aB, bB=bB,
                                         dS_ref=float(pmag.modelG(lam_ref, aA, bA) - pmag.modelG(lam_ref, aB, bB)))
    pv = [t12[c][k] for c, _, _ in pl.COMPARISONS for k in ("p_joint", "p_ref")]
    hv = pmag.holm(pv)
    for i, (c, _, _) in enumerate(pl.COMPARISONS):
        t12[c]["p_joint_holm"], t12[c]["p_ref_holm"] = float(hv[2 * i]), float(hv[2 * i + 1])
    out["S12_weighted"] = dict(tests=t12)
    # S13 leave-one-cluster-out
    loo = {}
    for name, A, B in pl.COMPARISONS:
        cA, cB = ct0[ct0.interval == A], ct0[ct0.interval == B]
        rows = []
        for c in list(cA.index) + list(cB.index):
            a_, b_ = cA.drop(c, errors="ignore"), cB.drop(c, errors="ignore")
            if len(a_) < 3 or len(b_) < 3:
                continue
            r = pl.comparison_test(a_, b_, lam_ref, 2000, np.random.default_rng(4))
            fa = pmag.fitG(a_.lam.values, a_.Sb.values); fb = pmag.fitG(b_.lam.values, b_.Sb.values)
            rows.append(dict(dropped=c, dS_ref=float(pmag.modelG(lam_ref, fa[0], fa[1]) - pmag.modelG(lam_ref, fb[0], fb[1])),
                             p_joint=r["p_joint"], p_ref=r["p_ref"], p_dir=r["p_dir"]))
        df = pd.DataFrame(rows); df.to_csv(os.path.join(W, "work", f"loo_{name}.csv"), index=False)
        loo[name] = dict(n=len(df), dS_ref_range=[float(df.dS_ref.min()), float(df.dS_ref.max())],
                         p_ref_range=[float(df.p_ref.min()), float(df.p_ref.max())],
                         p_joint_range=[float(df.p_joint.min()), float(df.p_joint.max())],
                         p_dir_range=[float(df.p_dir.min()), float(df.p_dir.max())],
                         most_influential=df.loc[(df.dS_ref - df.dS_ref.median()).abs().idxmax()].to_dict())
    out["S13_loo"] = loo
    # S14 common latitude range
    t14 = {}; f14 = {}
    for name, A, B in pl.COMPARISONS:
        cA, cB = ct0[ct0.interval == A], ct0[ct0.interval == B]
        lo = max(cA.lam.min(), cB.lam.min()); hi = min(cA.lam.max(), cB.lam.max())
        a_, b_ = cA[(cA.lam >= lo) & (cA.lam <= hi)], cB[(cB.lam >= lo) & (cB.lam <= hi)]
        if len(a_) >= 3 and len(b_) >= 3:
            t14[name] = pl.comparison_test(a_, b_, lam_ref, P_MAIN, np.random.default_rng(5))
            fa = pmag.fitG(a_.lam.values, a_.Sb.values); fb = pmag.fitG(b_.lam.values, b_.Sb.values)
            t14[name].update(lam_range=[float(lo), float(hi)],
                             dS_ref=float(pmag.modelG(lam_ref, fa[0], fa[1]) - pmag.modelG(lam_ref, fb[0], fb[1])))
    out["S14_common_lat"] = dict(tests=t14)
    dump("sens", out)


def stage_power():
    e, meta, ct, preps, lam_ref = primary()
    sb = boot_cache(preps, pl.PRIMARY["cutoff"], "primary")
    sig2 = pd.Series({c: float(np.var(sb[c][:, pl.STAT_COLS.index("Sb")], ddof=1)) for c in ct.index})
    rng = np.random.default_rng(99)
    NS, NP = 300, 999
    res = {}
    for name, A, B in pl.COMPARISONS:
        cA, cB = ct[ct.interval == A].copy(), ct[ct.interval == B].copy()
        sub = pd.concat([cA, cB])
        a0, b0, rss = pmag.fitG(sub.lam.values, sub.Sb.values)
        tau2 = max(0.0, rss / (len(sub) - 2) - float(sig2[sub.index].mean()))
        sd = np.sqrt(sig2[sub.index].values + tau2)
        nA = len(cA)
        G0 = float(pmag.modelG(lam_ref, a0, b0))
        scen = [("null", 0.0, 0.0)] + [("dS", d, 0.0) for d in (1, 2, 3, 4, 5, 6)] + [("db", 0.0, x) for x in (0.05, 0.10, 0.15)]
        rr = {}
        for kind, dS, db in scen:
            aA, bA = a0, b0
            if kind == "dS":
                aA = float(np.sqrt(max(0.0, (G0 - dS) ** 2 - (b0 * lam_ref) ** 2)))
            if kind == "db":
                bA = b0 + db
            mu = np.r_[pmag.modelG(cA.lam.values, aA, bA), pmag.modelG(cB.lam.values, a0, b0)]
            pj, pr = [], []
            for s in range(NS):
                y = np.clip(mu + rng.normal(0, sd), 0, None)
                tA = cA.assign(Sb=y[:nA]); tB = cB.assign(Sb=y[nA:])
                r = pl.comparison_test(tA, tB, lam_ref, NP, rng)
                pj.append(r["p_joint"]); pr.append(r["p_ref"])
            pj, pr = np.array(pj), np.array(pr)
            rr[f"{kind}_{dS if kind=='dS' else db}"] = dict(
                aA=aA, bA=bA, true_dS_ref=float(pmag.modelG(lam_ref, aA, bA) - G0),
                power_joint_a05=float((pj < 0.05).mean()), power_ref_a05=float((pr < 0.05).mean()),
                power_joint_a05_6=float((pj < 0.05 / 6).mean()), power_ref_a05_6=float((pr < 0.05 / 6).mean()))
            print(name, kind, dS, db, rr[f"{kind}_{dS if kind=='dS' else db}"], flush=True)
        res[name] = dict(a0=a0, b0=b0, tau2=tau2, mean_sigma2=float(sig2[sub.index].mean()), nA=nA, nB=len(cB),
                         n_sim=NS, n_perm=NP, scenarios=rr)
        dump("power", res)


def stage_explore():
    e, meta, ct, preps, lam_ref = primary()
    pre = ct[ct.interval == "PRE"]
    a, b, _ = pmag.fitG(pre.lam.values, pre.Sb.values)
    res_ = pre.Sb.values - pmag.modelG(pre.lam.values, a, b)
    hyper = ((pre.age >= 155) & (pre.age <= 171)).values
    d0 = res_[hyper].mean() - res_[~hyper].mean()
    rng = np.random.default_rng(13); P = 10000; c = 0
    for _ in range(P):
        h = rng.permutation(hyper)
        c += abs(res_[h].mean() - res_[~h].mean()) >= abs(d0) - 1e-12
    out = dict(jurassic_155_171=dict(n_hyper=int(hyper.sum()), n_other=int((~hyper).sum()),
                                     clusters=list(pre.index[hyper]), mean_resid_diff_deg=float(d0), p_perm=(1 + c) / (1 + P)),
               reversal_rate_quoted_D19={"CNS": "~0.05 /Myr", "PRE": "~4.6 /Myr", "RECENT": "4.4-4.8 /Myr (0-5, 0-10 Ma)"},
               note="exploratory, no inferential claim; reversal rates quoted from Doubrovine et al. 2019 (GTS2012)")
    dump("explore", out)
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    os.makedirs(os.path.join(W, "work"), exist_ok=True)
    for st in sys.argv[1:]:
        globals()["stage_" + st]()
