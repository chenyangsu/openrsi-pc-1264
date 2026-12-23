"""Unit tests of code/pmag.py on synthetic data and on published VGP columns (no dispersion of real data)."""
import os, sys
import numpy as np
import pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pmag
from load_data import load_d19, load_lhuillier

rng = np.random.default_rng(1)


def fisher_sample(mean_xyz, kappa, N):
    # sample around +z then rotate to mean
    u = rng.random(N)
    w = 1 + np.log(u + (1 - u) * np.exp(-2 * kappa)) / kappa
    phi = 2 * np.pi * rng.random(N)
    r = np.sqrt(1 - w ** 2)
    x = np.stack([r * np.cos(phi), r * np.sin(phi), w], 1)
    z = np.array([0, 0, 1.0]); m = mean_xyz / np.linalg.norm(mean_xyz)
    v = np.cross(z, m); s = np.linalg.norm(v); c = z @ m
    if s < 1e-12:
        return x if c > 0 else -x
    vx = np.array([[0, -v[2], v[1]], [v[2], 0, -v[0]], [-v[1], v[0], 0]])
    Rm = np.eye(3) + vx + vx @ vx * ((1 - c) / s ** 2)
    return x @ Rm.T


def test_vgp_vs_d19():
    d = load_d19()
    pl, po = pmag.vgp(d.lat, d.lon, d.dec, d.inc)
    a = pmag.ll2xyz(pl, po); b = pmag.ll2xyz(d.vgp_lat_pub, d.vgp_lon_pub)
    ang = np.minimum(pmag.angle(a, b), pmag.angle(-a, b))
    ok = np.isfinite(ang)
    print("VGP vs D19 published: n=%d median %.3f deg, 99th pct %.3f, max %.2f" % (ok.sum(), np.median(ang[ok]), np.percentile(ang[ok], 99), ang[ok].max()))
    assert np.median(ang[ok]) < 0.1


def test_vgp_vs_lhuillier():
    for cid in ["20193", "20245"]:
        d = load_lhuillier(cid)
        pl, po = pmag.vgp(d.lat, d.lon, d.dec, d.inc)
        a = pmag.ll2xyz(pl, po); b = pmag.ll2xyz(d.vgp_lat_pub.astype(float), d.vgp_lon_pub.astype(float))
        ang = np.minimum(pmag.angle(a, b), pmag.angle(-a, b))
        print("VGP vs MagIC %s published: median %.3f, max %.3f deg" % (cid, np.nanmedian(ang), np.nanmax(ang)))


def test_S_fisher():
    K = 30.0
    v = fisher_sample(np.array([0, 0, 1.0]), K, 20000)
    m, R = pmag.fisher_mean(v)
    S = np.sqrt(np.sum(pmag.angle(v, m) ** 2) / (len(v) - 1))
    print("Fisher K=30: S=%.3f, 81/sqrt(K)=%.3f" % (S, 81 / np.sqrt(K)))
    assert abs(S - 81 / np.sqrt(K)) < 0.3


def test_within_site_correction():
    # synthetic: true VGP scatter K=40 at site lat 40, site-level noise k=60, n=6 -> Sb ~ 81/sqrt(40)
    from pmag import dir2xyz, xyz2dir
    slat = 40.0; slon = 0.0
    Np = 3000
    vg = fisher_sample(np.array([0, 0, 1.0]), 40.0, Np)
    plat, plon = pmag.xyz2ll(vg)
    # direction at the site produced by a dipole at (plat, plon): compute via inverse of VGP: use numeric search
    # simpler: generate directions directly with Fisher noise in direction space around GAD and check s_b
    inc_gad = np.degrees(np.arctan(2 * np.tan(np.radians(slat))))
    mean_dir = dir2xyz(0.0, inc_gad)
    dirs = fisher_sample(mean_dir, 25.0, Np)  # between-site direction scatter s = 81/5 = 16.2
    k = np.full(Np, 60.0); n = np.full(Np, 6.0)
    # add within-site noise: site mean of n samples from Fisher(k) ~ Fisher(n k) approx
    noisy = np.array([fisher_sample(x, 6 * 60.0, 1)[0] for x in dirs])
    dec, inc = xyz2dir(noisy)
    st = pmag.dataset_stats(np.full(Np, slat), np.full(Np, slon), dec, inc, k, n, cutoff=None)
    print("direction-space sb=%.2f (true 16.20), s=%.2f; VGP Sb=%.2f" % (st["sb"], st["s"], st["Sb"]))
    assert abs(st["sb"] - 81 / 5.0) < 0.6


def test_sc_group():
    dec = np.array([10, 10.5, 40, 40.2, 40.1, 200]); inc = np.array([50, 50.2, 30, 30.1, 30, -20.0])
    k = np.full(6, 200.0); n = np.full(6, 8.0)
    lab = pmag.sc_group(dec, inc, k, n)
    print("sc_group labels", lab)
    assert list(lab) == [0, 0, 1, 1, 1, 2]


def test_grid_vs_ls():
    lam = rng.uniform(0, 80, 25); S = pmag.modelG(lam, 11, 0.22) + rng.normal(0, 2, 25)
    a, b, r = pmag.fitG(lam, S)
    G = pmag.GridG(lam, S)
    ag, bg, rg = G.fit(np.ones((1, 25)))
    print("LS a=%.3f b=%.4f rss=%.3f | grid a=%.2f b=%.3f rss=%.3f" % (a, b, r, ag[0], bg[0], rg[0]))
    assert abs(rg[0] - r) / r < 0.01


def test_holm():
    adj = pmag.holm([0.01, 0.04, 0.03, 0.2])
    print("holm", adj)
    assert np.allclose(adj, [0.04, 0.09, 0.09, 0.2])


# ---- revision 1 (post hoc, in response to review): PSV10 clusters, longitude evidence, Engbers counts ----

def _orig(cid):
    from load_data import magic_tables, DATA
    return magic_tables(os.path.join(DATA, f"magic_{cid}", cid, f"magic_contribution_{cid}.txt"))


def test_psv10_clusters():
    from load_data import load_psv10, psv10_tables, psv10_sc_composites
    p = load_psv10(); s, _ = psv10_tables()
    q = p[p.flag == ""]
    ncit = q.groupby("cluster").ref.nunique()
    x = pmag.ll2xyz(q.lat.values, q.lon.values)
    maxd = {}
    for c in sorted(set(q.cluster)):
        j = np.flatnonzero(q.cluster.values == c); xx = x[j]; m = xx.sum(0); m /= np.linalg.norm(m)
        maxd[c] = float(pmag.angle(xx, m).max())
    kenya = p[pd.to_numeric(p.site, errors="coerce").between(1506, 1526) & (p.ref == "10.1029/2009GC002863")]
    drop, sc = psv10_sc_composites(s)
    names = set()
    for a in s.loc[~s.site.astype(str).str.startswith("SC-"), "site_alternatives"].fillna("").astype(str):
        names.update(a.split(":"))
    out = dict(n_clusters=int(p.cluster.nunique()), max_citations_per_cluster=int(ncit.max()),
               max_site_distance_from_cluster_mean_deg=max(maxd.values()), worst_cluster=max(maxd, key=maxd.get),
               kenya_rows_1506_1526_cluster=sorted(set(kenya.cluster)), n_kenya_rows=len(kenya),
               jan_mayen_citations=sorted(set(p[p.cluster == "PSV10-2-Jan"].ref)),
               flagged_rows=p.loc[p.flag != "", ["cluster", "site", "lat", "lon", "flag"]].to_dict("records"),
               sc_composites=dict(sc, n_rows_after=int(len(p)), n_rows_before=int(len(s)),
                                  n_sc_rows_left=int(p.site.str.startswith("SC-").sum())))
    print("PSV10 clusters:", {k: v for k, v in out.items() if k != "sc_composites"}, "| SC:", {k: v for k, v in sc.items() if k != "rule"})
    assert out["max_citations_per_cluster"] == 1 and out["max_site_distance_from_cluster_mean_deg"] < 5.0
    assert out["kenya_rows_1506_1526_cluster"] == ["PSV10-60-2"] and len(kenya) == 21
    assert out["jan_mayen_citations"] == ["10.1002/ggge.20174"]
    assert len(out["flagged_rows"]) == 1 and out["flagged_rows"][0]["site"] == "1777"
    assert sc["n_sc_rows"] == 74 and sc["n_dropped"] == 73 and [k["site"] for k in sc["kept"]] == ["SC-017"]
    assert out["sc_composites"]["n_sc_rows_left"] == 1 and len(p) == len(s) - 73
    return out


def test_psv10_lon_evidence():
    from load_data import load_psv10, psv10_tables, PSV10_CB04_LON_INFERRED
    p = load_psv10(); s, _ = psv10_tables(); p["alt"] = s.loc[p.index, "site_alternatives"].fillna("").astype(str).values
    out = {}
    o = _orig("19145")["sites"].set_index("site")
    g = p[p.cluster == "PSV10-46"]
    dl = [abs(r.lon - o.loc[r.alt, "lon"]) for r in g.itertuples()]; da = [abs(r.lat - o.loc[r.alt, "lat"]) for r in g.itertuples()]
    out["PSV10-46_vs_MagIC19145"] = dict(n_sites=len(g), max_abs_lon_diff_deg=float(max(dl)), max_abs_lat_diff_deg=float(max(da)),
                                        lon_range=[float(g.lon.min()), float(g.lon.max())])
    o = _orig("16342")["sites"].set_index("site")
    g = p[p.cluster == "PSV10-19"]
    dl = [abs(r.lon - o.loc[r.alt.split(":"), "lon"].mean()) for r in g.itertuples()]
    da = [abs(r.lat - o.loc[r.alt.split(":"), "lat"].mean()) for r in g.itertuples()]
    out["PSV10-19_vs_MagIC16342"] = dict(n_sites=len(g), max_abs_lon_diff_deg=float(max(dl)), max_abs_lat_diff_deg=float(max(da)),
                                        lon_range=[float(g.lon.min()), float(g.lon.max())],
                                        note="PSV10 rows that combine several original sites compared with the mean of those sites")
    o = _orig("18675")["sites"]; o = o[o.dir_dec.notna()].set_index("site")
    r = o.loc["CB04"]; pub = pmag.ll2xyz(r.vgp_lat, r.vgp_lon)
    ang = lambda lon: float(pmag.angle(pmag.ll2xyz(*pmag.vgp(r.lat, lon, r.dir_dec, r.dir_inc)), pub))
    others = [float(pmag.angle(pmag.ll2xyz(*pmag.vgp(q.lat, q.lon, q.dir_dec, q.dir_inc)), pmag.ll2xyz(q.vgp_lat, q.vgp_lon)))
              for i, q in o.iterrows() if i != "CB04"]
    grid = np.arange(250.0, 260.0001, 0.001); mis = np.array([ang(x) for x in grid])
    out["PSV10-35_site1777_CB04_vs_MagIC18675"] = dict(
        published_vgp=[float(r.vgp_lat), float(r.vgp_lon)], lon_in_PSV10_and_MagIC18675=float(r.lon),
        vgp_misfit_deg_with_lon_219_354=ang(219.354), vgp_misfit_deg_with_lon_140_646=ang(140.646),
        vgp_misfit_deg_with_inferred_lon=ang(PSV10_CB04_LON_INFERRED), inferred_lon=PSV10_CB04_LON_INFERRED,
        lon_minimizing_vgp_misfit=float(grid[mis.argmin()]), min_vgp_misfit_deg=float(mis.min()),
        vgp_misfit_deg_other_16_sites=dict(median=float(np.median(others)), max=max(others)),
        lon_range_other_sites=[float(o.drop("CB04").lon.min()), float(o.drop("CB04").lon.max())],
        revision_1_treatment="flagged and excluded (primary); inferred lon in sensitivity S18 only",
        flag_in_load=str(p.loc[(p.site == "1777") & (p.cluster == "PSV10-35"), "flag"].iloc[0]))
    print("lon evidence:", out)
    assert out["PSV10-46_vs_MagIC19145"]["max_abs_lon_diff_deg"] < 1e-3 and out["PSV10-46_vs_MagIC19145"]["max_abs_lat_diff_deg"] < 1e-3
    assert out["PSV10-19_vs_MagIC16342"]["max_abs_lon_diff_deg"] < 0.02
    c = out["PSV10-35_site1777_CB04_vs_MagIC18675"]
    assert c["vgp_misfit_deg_with_lon_219_354"] > 1.0 and c["vgp_misfit_deg_with_inferred_lon"] <= c["vgp_misfit_deg_other_16_sites"]["max"]
    return out


def test_engbers():
    from load_data import load_engbers, load_d19
    e = load_engbers(); a = e.age
    out = dict(n_sites=len(e), age_min=float(a.min()), age_max=float(a.max()), n_74_84=int(((a >= 74) & (a <= 84)).sum()),
               n_66_84=int(((a >= 66) & (a <= 84)).sum()), n_location_citation_clusters=int(e.cluster.nunique()))
    o = _orig("17586")["locations"]; car = o[o.location == "Carmacks Group"].iloc[0]
    g = e[e.name == "Cordillera"]
    out["Cordillera_vs_MagIC17586_Carmacks"] = dict(carmacks_lat_lon=[float(car.lat_s), float(car.lon_w)],
                                                    rev1_lat_range=[float(g.lat.min()), float(g.lat.max())],
                                                    rev1_lon_range=[float(g.lon.min()), float(g.lon.max())])
    d = load_d19(); d = d[d.cluster == "NPW17-41"]; g = e[e.name == "Montana"]
    out["Montana_vs_D19_NPW17-41"] = dict(d19_lon_range=[float(d.lon.min()), float(d.lon.max())],
                                         rev1_lon_range=[float(g.lon.min()), float(g.lon.max())])
    print("Engbers:", out)
    assert (out["n_sites"], out["age_min"], out["age_max"], out["n_74_84"], out["n_66_84"]) == (1667, 23.3, 82.0, 110, 378)
    assert abs(np.median(e[e.name == "Cordillera"].lon) - float(car.lon_w)) < 1.5
    return out


if __name__ == "__main__":
    import json
    res = {}
    for f in [test_vgp_vs_d19, test_vgp_vs_lhuillier, test_S_fisher, test_within_site_correction, test_sc_group, test_grid_vs_ls, test_holm,
              test_psv10_clusters, test_psv10_lon_evidence, test_engbers]:
        res[f.__name__] = dict(passed=True, details=f())
    os.makedirs(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "work"), exist_ok=True)
    json.dump(res, open(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "work", "tests_unit.json"), "w"),
              indent=1, default=float)
    print("ALL UNIT TESTS PASSED")
