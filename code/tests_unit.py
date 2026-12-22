"""Unit tests of code/pmag.py on synthetic data and on published VGP columns (no dispersion of real data)."""
import os, sys
import numpy as np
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


if __name__ == "__main__":
    for f in [test_vgp_vs_d19, test_vgp_vs_lhuillier, test_S_fisher, test_within_site_correction, test_sc_group, test_grid_vs_ls, test_holm]:
        f()
    print("ALL UNIT TESTS PASSED")
