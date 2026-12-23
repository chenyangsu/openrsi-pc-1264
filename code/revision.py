"""Revision 1 (post hoc, in response to review): machine-readable record of what changed relative to v1.

Writes revision/changes.json (every changed value: v1 vs revision 1, with its file and JSON path) and
revision/checks.json (prespec hash, unit tests, PSV10 cluster checks, Engbers et al. 2024 counts and selection,
Monte Carlo error of S10, reproducibility comparison if revision/reproducibility.json exists).
v1 outputs are read from results/v1_original/ and notes/v1_original_claims.json (frozen copies).
"""
import glob, hashlib, json, os, re, sys
import numpy as np
import pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pmag
import pipeline as pl
from load_data import W, psv10_tables, psv10_cluster_labels, load_engbers

R = os.path.join(W, "results"); V1 = os.path.join(R, "v1_original"); OUT = os.path.join(W, "revision")
os.makedirs(OUT, exist_ok=True)
ld = lambda p: json.load(open(p))
sha = lambda p: hashlib.sha256(open(p, "rb").read()).hexdigest()
IGNORE = {"runtime_s"}


def flat(o, pre=""):
    out = {}
    if isinstance(o, dict):
        for k, v in o.items():
            if k in IGNORE:
                continue
            out.update(flat(v, f"{pre}.{k}" if pre else str(k)))
    elif isinstance(o, list):
        for i, v in enumerate(o):
            out.update(flat(v, f"{pre}[{i}]"))
    else:
        out[pre] = o
    return out


def num(x):
    return isinstance(x, (int, float)) and not isinstance(x, bool)


def sig(x, n):
    return 0.0 if abs(x) < 1e-9 else float(f"{x:.{n}g}")


def diff(old, new, fname, rounded_old=False):
    """Changed leaves. rounded_old: v1 values were rounded to 3-4 significant figures (results.json), so a value is
    unchanged if the revision-1 value rounds to the v1 value at 3 or 4 significant figures."""
    a, b = flat(old), flat(new)
    rows = []
    for p in sorted(set(a) | set(b)):
        o, n = a.get(p, "<absent>"), b.get(p, "<absent>")
        if num(o) and num(n):
            same = (o == n) or (rounded_old and (o == sig(n, 4) or o == sig(n, 3) or (abs(o) < 1e-9 and abs(n) < 1e-9)))
            if np.isnan(o) and np.isnan(n):
                same = True
        else:
            same = o == n
        if not same:
            rows.append(dict(file=fname, path=p, v1=o, revision_1=n))
    return rows


# ---------------- changes.json ----------------
changes = dict(note="v1 = frozen copies in results/v1_original and notes/v1_original_claims.json; revision 1 = current files. "
                    "results.json v1 values were rounded to 3-4 significant figures; a results.json value counts as changed only "
                    "if the revision-1 value does not round to it. raw_*.json and validation.json are compared exactly. "
                    "runtime_s fields are ignored.",
               results_json=diff(ld(os.path.join(V1, "results.json")), ld(os.path.join(R, "results.json")),
                                 "results/results.json", rounded_old=True), raw={})
for f in sorted(glob.glob(os.path.join(R, "raw_*.json"))) + [os.path.join(R, "validation.json")]:
    b = os.path.basename(f); old = os.path.join(V1, b)
    changes["raw"][b] = diff(ld(old), ld(f), f"results/{b}") if os.path.exists(old) else "new file in revision 1"
c1 = pd.read_csv(os.path.join(V1, "clusters_primary.csv"), index_col=0)
c2 = pd.read_csv(os.path.join(R, "clusters_primary.csv"), index_col=0)
cols = ["interval", "n_sites", "n_entries", "N", "lam", "Sb", "Sb_lo", "Sb_hi", "lam_inc", "sb", "sb_lo", "sb_hi"]
pc = []
for c in sorted(set(c1.index) | set(c2.index)):
    o = c1.loc[c, cols].to_dict() if c in c1.index else None
    n = c2.loc[c, cols].to_dict() if c in c2.index else None
    if o != n:
        pc.append(dict(cluster=c, v1=o, revision_1=n))
changes["clusters_primary_csv"] = pc
changes["counts"] = {k: (len(v) if isinstance(v, list) else v) for k, v in changes["raw"].items()}
changes["counts"].update(results_json=len(changes["results_json"]), clusters_primary_csv=len(pc))
json.dump(changes, open(os.path.join(OUT, "changes.json"), "w"), indent=1, default=float)

# ---------------- checks.json ----------------
log = open(os.path.join(W, "log.md"), encoding="utf-8").read()
rec = re.search(r"prespec\.json written BEFORE.*?sha256 ([0-9a-f]{64})", log).group(1)
before = ld(os.path.join(W, "work", "prespec_before.json"))
checks = {"prespec": dict(recorded_in_log_md=rec, before_revision=before,
                          after_revision=dict(sha256=sha(os.path.join(R, "prespec.json")),
                                              matches_log=sha(os.path.join(R, "prespec.json")) == rec),
                          v1_original_copy_sha256=sha(os.path.join(V1, "prespec.json")))}
checks["unit_tests"] = ld(os.path.join(W, "work", "tests_unit.json"))

# PSV10 clusters before (MagIC location field, every row) and after (revision-1 loader)
import load_data as ldm
s, L = psv10_tables()
_, _, audit = psv10_cluster_labels(s, L)
_, sc_audit = ldm.psv10_sc_composites(s)
p_new = ldm.load_psv10(); p_used = p_new[p_new.flag == ""]
loc_old = s["location"].astype(str); lon_old = s["lon"].astype(float); lat_all = s["lat"].astype(float)
loc_new = p_used.cluster.str.replace("PSV10-", "", n=1)


def spread(loc, lat, lon):
    x = pmag.ll2xyz(lat.values, lon.values); out = {}
    for c in sorted(set(loc)):
        j = np.flatnonzero(loc.values == c); m = x[j].sum(0); m /= np.linalg.norm(m)
        out[c] = float(pmag.angle(x[j], m).max())
    return out


sp_old, sp_new = spread(loc_old, lat_all, lon_old), spread(loc_new, p_used.lat, p_used.lon)
ncit_old = s.groupby(loc_old.values).citations.nunique(); ncit_new = p_used.groupby(loc_new.values).ref.nunique()
mv = pd.DataFrame(audit["moves"])
dist = pd.DataFrame(list(mv.nearest_site_distance_deg)) if len(mv) else pd.DataFrame()
loc_pt = {str(r.location): (float(r.lat_s), float(r.lon_w)) for r in L.itertuples()}
tab_mismatch = []
for c in sorted(set(loc_new)):
    j = np.flatnonzero(loc_new.values == c)
    m = pmag.ll2xyz(p_used.lat.values[j], p_used.lon.values[j]).sum(0)
    d = float(pmag.angle(m / np.linalg.norm(m), pmag.ll2xyz(*loc_pt[c])))
    if d > 2.0:
        tab_mismatch.append(dict(location=c, site_mean_vs_locations_table_deg=d, locations_table_lat_lon=list(loc_pt[c])))
cnt_old = loc_old.value_counts(); cnt_new = loc_new.value_counts()


def recent_fit(fixes, cb04_lon=None):
    """Point estimates of the primary 0-10 Ma (and CNS - 0-10 Ma) Model G fit with a subset of the PSV10 fixes."""
    A = pd.concat([ldm.load_d19(), ldm.load_psv10(fixes), ldm.load_lhuillier("20193"), ldm.load_lhuillier("20245"),
                   ldm.load_engbers()], ignore_index=True)
    A = A[~(A.source.str.startswith("MagIC") & (A.kind == "DG"))].copy(); A["flag"] = A["flag"].fillna("")
    pl._ALL = A
    cfg = dict(pl.PRIMARY); cfg["cb04_lon"] = cb04_lon
    e, meta = pl.build(cfg); ct, _ = pl.cluster_table(e, meta, cfg["cutoff"])
    lam_ref = float(np.median(np.abs(ct[ct.interval == "CNS"].lam)))
    f = pl.fit_interval(ct[ct.interval == "RECENT"]); fc = pl.fit_interval(ct[ct.interval == "CNS"])
    S = float(pmag.modelG(lam_ref, f["a"], f["b"])); Sc = float(pmag.modelG(lam_ref, fc["a"], fc["b"]))
    r = ct[ct.interval == "RECENT"]
    return dict(n_datasets=int(len(r)), n_entries=int(r.n_entries.sum()), N_after_cutoff=int(r.N.sum()), a_deg=f["a"], b=f["b"],
                S_at_lambda_ref_deg=S, dS_ref_C2_deg=Sc - S)


steps = [("v1 (no fix)", ()), ("+ Kenya move", ("move",)), ("+ longitude corrections (46, 19)", ("move", "lon")),
         ("+ CB04 excluded", ("move", "lon", "cb04")), ("+ SC composites dropped (= revision 1 primary)", ("move", "lon", "cb04", "sc"))]
attrib = [dict(step=nm, fixes=list(fx), **recent_fit(fx)) for nm, fx in steps]
attrib.append(dict(step="revision 1 with CB04 at the inferred lon (as S18)", fixes=list(ldm.PSV10_FIXES),
                   **recent_fit(ldm.PSV10_FIXES, ldm.PSV10_CB04_LON_INFERRED)))
pl._ALL = None
v1p = pd.read_csv(os.path.join(V1, "clusters_primary.csv"), index_col=0); r1p = c2
sens = ld(os.path.join(R, "raw_sens.json")); sens1 = ld(os.path.join(V1, "raw_sens.json"))
cb = s[(s.site.astype(str) == ldm.PSV10_CB04[1]) & (s.location.astype(str) == ldm.PSV10_CB04[0])].iloc[0]
checks["psv10_clusters"] = {
    "rule_v1": "cluster = MagIC 19621 location field; every row used",
    "rule_revision_1": "code/load_data.py load_psv10: (1) lon of locations 46 and 19 -> 360 - lon (original-study MagIC files); "
                       "(2) rows whose citation differs from their location's citation moved to the same-citation location holding "
                       "the nearest correctly labelled site; (3) site 1777 (CB04) flagged and excluded; (4) SC- composite rows "
                       "dropped when every member flow is a separate row of the same location",
    "n_rows": int(len(s)), "n_rows_used_revision_1": int(len(p_used)),
    "n_clusters_v1": int(loc_old.nunique()), "n_clusters_revision_1": int(loc_new.nunique()),
    "clusters_with_more_than_one_citation_v1": {k: int(v) for k, v in ncit_old[ncit_old > 1].items()},
    "clusters_with_more_than_one_citation_revision_1": {k: int(v) for k, v in ncit_new[ncit_new > 1].items()},
    "max_site_distance_from_cluster_mean_deg_v1_top5": dict(sorted(sp_old.items(), key=lambda kv: -kv[1])[:5]),
    "max_site_distance_from_cluster_mean_deg_revision_1_top5": dict(sorted(sp_new.items(), key=lambda kv: -kv[1])[:5]),
    "rows_per_cluster_changed": {c: dict(v1=int(cnt_old.get(c, 0)), revision_1=int(cnt_new.get(c, 0)))
                                 for c in sorted(set(cnt_old.index) | set(cnt_new.index)) if cnt_old.get(c, 0) != cnt_new.get(c, 0)},
    "moves": dict(n_rows=int(len(mv)), from_to=sorted({f"{a} -> {b}" for a, b in zip(mv.from_location, mv.to_location)}),
                  site_ids=[str(x) for x in mv.site], citation=sorted(set(mv.citation)),
                  nearest_site_distance_deg={c: dict(min=float(dist[c].min()), median=float(dist[c].median()), max=float(dist[c].max()))
                                             for c in dist.columns},
                  lat_range=[float(s.loc[mv.row, "lat"].min()), float(s.loc[mv.row, "lat"].max())],
                  lon_range=[float(s.loc[mv.row, "lon"].min()), float(s.loc[mv.row, "lon"].max())]),
    "lon_corrections": audit["lon_corrections"],
    "flagged_and_excluded": [dict(location=ldm.PSV10_CB04[0], site=ldm.PSV10_CB04[1], site_alternatives=ldm.PSV10_CB04[2],
                                  lat=float(cb.lat), lon_stored=float(cb.lon), inferred_lon=ldm.PSV10_CB04_LON_INFERRED,
                                  used_in="S18_CB04_lon_inferred only", evidence=ldm.PSV10_CB04_NOTE)],
    "sc_composites": sc_audit,
    "recent_S_attribution": dict(lambda_ref_note="lambda_ref = median CNS |lambda| (unchanged by PSV10 fixes)", steps=attrib),
    "site_positions_vs_MagIC_locations_table_gt_2deg_revision_1": tab_mismatch,
    "locations_table_fields_used": "Only 'citations' (move rule) and 'location_alternatives' (cluster name; S11 locality grouping by "
                                   "name plus mean site positions). Positions, ages and n of the locations table are not used; "
                                   "site-level lat, lon and age are. Locations 31 and 42 (swapped locations-table position, age and "
                                   "n) both have location_alternatives 'Mexico', so nothing used depends on the swap.",
    "location_label_note": "Labels '1-Jan' and '2-Jan' are spreadsheet-converted '1-1' and '1-2' (Spitsbergen, Jan Mayen); kept as labels.",
    "other_sources_checked": "D19 data sets (DSID) are D19's own multi-study compilations (6 DSIDs cite 2-9 references; max site "
                             "distance from the data-set mean 8.1 deg, Lesotho basalts); kept as defined by D19 (prespec). "
                             "Kupol and Valunistoye: one study each. Engbers et al. 2024 clusters = (location, citation).",
    "primary_sample": dict(v1=v1p.groupby("interval").size().to_dict(), revision_1=r1p.groupby("interval").size().to_dict(),
                           entered=sorted(set(r1p.index) - set(v1p.index)), left=sorted(set(v1p.index) - set(r1p.index)),
                           per_cluster_changes=[x for x in pc if x["cluster"].startswith("PSV10")]),
    "S11_psv10_localities_n_RECENT": dict(v1=sens1["S11_psv10_localities"]["fits"]["RECENT"]["n"],
                                          revision_1=sens["S11_psv10_localities"]["fits"]["RECENT"]["n"]),
}

# Engbers et al. 2024 (MagIC 20507): counts and selection
e = load_engbers(); a = e.age
dup = pl.engbers_duplicates(); P = pl.PRIMARY
rows = []
for c, g in e.groupby("cluster", sort=False):
    med = float(np.median(g.age))
    gp = g[(g.n >= P["n_min"]) & (g.k.fillna(-1) >= P["k_min"]) & np.isfinite(g.dec) & np.isfinite(g.inc)].sort_values("order")
    gp = gp[~gp[["lat", "lon", "dec", "inc", "k", "n"]].round(2).astype(str).agg("|".join, axis=1).duplicated().values]
    N = len(gp)
    if N > 1:
        N = len(np.unique(pmag.sc_group(gp.dec.values, gp.inc.values, gp.k.values, gp.n.values, 0.05)))
    in74, in66 = 74 <= med < 84, 66 <= med < 84
    if not in66:
        dec = "outside 66-84 Ma (median site age)"
    elif c in dup:
        dec = "excluded: " + dup[c] + ("; would pass the primary criteria" if N >= P["N_min"] else
                                       f"; also fails N >= {P['N_min']} (N = {N})")
    elif N < P["N_min"]:
        dec = f"excluded: N = {N} < {P['N_min']} after n >= {P['n_min']}, k >= {P['k_min']} and serial-correlation grouping"
    else:
        dec = "added (S16, S17)" + ("" if not in74 else " and S15")
    rows.append(dict(cluster=c, location=g.name.iloc[0], citation=g.ref.iloc[0], n_sites=len(g), median_age_Ma=med,
                     age_range_Ma=[float(g.age.min()), float(g.age.max())], n_sites_74_84=int(((g.age >= 74) & (g.age <= 84)).sum()),
                     n_sites_66_84=int(((g.age >= 66) & (g.age <= 84)).sum()), n_pass_site_criteria=int(len(gp)),
                     N_after_sc=int(N), passes_primary_criteria=bool(N >= P["N_min"]), duplicate=c in dup,
                     in_window_74_84=in74, in_window_66_84=in66, decision=dec))
E = pd.DataFrame(rows)
E.to_csv(os.path.join(R, "engbers_selection.csv"), index=False)
checks["engbers_2024"] = {
    "magic_contribution": "20507 v1 (doi:10.7288/v4/magic/20507)",
    "counts_quoted_by_maintainers": dict(n_sites=1667, age_range_Ma=[23.3, 82.0], n_sites_74_84=110, n_sites_66_84=378),
    "counts_found": dict(n_sites=int(len(e)), age_range_Ma=[float(a.min()), float(a.max())],
                         n_sites_74_84_closed=int(((a >= 74) & (a <= 84)).sum()), n_sites_66_84_closed=int(((a >= 66) & (a <= 84)).sum()),
                         n_location_citation_clusters=int(e.cluster.nunique())),
    "selection_rule": "same as primary: n >= 4, k >= 50, within-cluster duplicate rows dropped, F-test serial-correlation grouping in "
                      "source-table order, N >= 10 after grouping, 45 deg cutoff in the statistics; cluster = (location, citation); "
                      "interval from the median site age; duplicates of D19 data sets or of Lhuillier et al. flows removed",
    "lon_corrections": {k: v for k, v in __import__("load_data").E24_LON_NEGATE.items()},
    "clusters_with_median_age_66_84": [r for r in rows if r["in_window_66_84"]],
    "n_added_74_84": int(sum(r["decision"].startswith("added") and r["in_window_74_84"] for r in rows)),
    "n_added_66_84": int(sum(r["decision"].startswith("added") for r in rows)),
    "internal_duplicates_note": "18 site pairs are exact duplicates between E24 'Tian Shan' (10.1016/j.tecto.2005.08.018) and 'Tien Shan' "
                                "(10.1360/03wd0515), both 59-62 Ma; outside every window used here. Site LL61 (Ethiopian Plateau, "
                                "10.1016/S0012-821X(98)00241-6) is listed twice with different directions; outside every window.",
    "window_note": "Windows are half-open on the median site age: [74, 84) Ma (pre-specified post-CNS) and [66, 84) Ma (post hoc). "
                   "Both Deccan studies have median age 66.0 Ma and enter only because 66.0 is inside [66, 84).",
    "chukotka_note": "E24 'Chukotka' (Lebedev et al. 2021, 80.6 Ma in E24) = Valunistoye sections VP3 and VP4 of Lhuillier et al. 2025 "
                     "(MagIC 20245, 66-73 Ma); excluded as the same flows, not added with either age.",
    "independent_check": "A separate read-only check (other agent, own scratch folder) found the same counts, the same duplicates "
                         "(Montana = NPW17-41, Chukotka = Valunistoye VP3/VP4, Patagonia = NPW17-44, Lhasa = NPW17-63, Gongju = "
                         "NPW17-39, Minusa = NPW17-43) and the same 5 qualifying 66-84 Ma studies.",
    "table_file": "results/engbers_selection.csv",
}
res = ld(os.path.join(R, "results.json")); res1 = ld(os.path.join(V1, "results.json"))
s10 = res["sensitivities"]["S10_update"]
checks["S10_update_monte_carlo"] = dict(
    n_permutations_v1=10000, n_permutations_revision_1=s10["n_permutations"],
    p_perm=s10["p_perm"], p_holm=s10["p_holm"], mc_se=s10["mc_se"], decision=s10["decision"],
    v1=dict(p_perm=res1["sensitivities"]["S10_update"]["p_perm"], p_holm=res1["sensitivities"]["S10_update"]["p_holm"],
            note="v1 used the v1 PSV10 clusters and 10,000 permutations"),
    mc_se_definition="binomial sqrt(p(1-p)/P); Holm: multiplier times the SE of the raw p that sets the adjusted value")
rp = os.path.join(OUT, "reproducibility.json")
checks["reproducibility"] = ld(rp) if os.path.exists(rp) else "not yet run (code/compare_runs.py writes revision/reproducibility.json)"
json.dump(checks, open(os.path.join(OUT, "checks.json"), "w"), indent=1, default=float)
print("changes:", changes["counts"])
print("prespec match:", checks["prespec"]["after_revision"]["matches_log"])
