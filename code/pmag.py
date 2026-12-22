"""Paleomagnetic utilities used by every script (no I/O).

Conventions: angles in degrees; unit vectors x=cos(lat)cos(lon), y=cos(lat)sin(lon), z=sin(lat)
for geographic points; for directions x=north, y=east, z=down.
"""
import numpy as np
from scipy import stats

D2R = np.pi / 180.0


def ll2xyz(lat, lon):
    lat = np.asarray(lat, float) * D2R
    lon = np.asarray(lon, float) * D2R
    return np.stack([np.cos(lat) * np.cos(lon), np.cos(lat) * np.sin(lon), np.sin(lat)], axis=-1)


def xyz2ll(x):
    x = np.asarray(x, float)
    x = x / np.linalg.norm(x, axis=-1, keepdims=True)
    lat = np.arcsin(np.clip(x[..., 2], -1, 1)) / D2R
    lon = np.mod(np.arctan2(x[..., 1], x[..., 0]) / D2R, 360.0)
    return lat, lon


def dir2xyz(dec, inc):
    dec = np.asarray(dec, float) * D2R
    inc = np.asarray(inc, float) * D2R
    return np.stack([np.cos(inc) * np.cos(dec), np.cos(inc) * np.sin(dec), np.sin(inc)], axis=-1)


def xyz2dir(x):
    x = np.asarray(x, float)
    x = x / np.linalg.norm(x, axis=-1, keepdims=True)
    inc = np.arcsin(np.clip(x[..., 2], -1, 1)) / D2R
    dec = np.mod(np.arctan2(x[..., 1], x[..., 0]) / D2R, 360.0)
    return dec, inc


def angle(u, v):
    """Angle (deg) between unit vectors (broadcast)."""
    c = np.clip(np.sum(u * v, axis=-1), -1.0, 1.0)
    return np.arccos(c) / D2R


def vgp(slat, slon, dec, inc):
    """Virtual geomagnetic pole (lat, lon) from site location and direction (Butler 1992 eqs)."""
    slat = np.asarray(slat, float) * D2R
    slon = np.asarray(slon, float) * D2R
    d = np.asarray(dec, float) * D2R
    i = np.asarray(inc, float) * D2R
    p = np.arctan2(2.0, np.tan(i))  # magnetic colatitude in [0, pi]
    sinplat = np.sin(slat) * np.cos(p) + np.cos(slat) * np.sin(p) * np.cos(d)
    plat = np.arcsin(np.clip(sinplat, -1, 1))
    cosplat = np.cos(plat)
    with np.errstate(invalid="ignore", divide="ignore"):
        beta = np.arcsin(np.clip(np.sin(p) * np.sin(d) / cosplat, -1, 1))
    cond = np.cos(p) >= np.sin(slat) * np.sin(plat)
    plon = np.where(cond, slon + beta, slon + np.pi - beta)
    return plat / D2R, np.mod(plon / D2R, 360.0)


def principal_axis(x):
    """Principal eigenvector of the orientation tensor of unit vectors x (N,3)."""
    T = x.T @ x
    w, v = np.linalg.eigh(T)
    e = v[:, -1]
    return e / np.linalg.norm(e)


def align(x, ref):
    """Flip unit vectors to lie within 90 deg of ref."""
    s = np.sign(x @ ref)
    s[s == 0] = 1
    return x * s[:, None]


def fisher_mean(x):
    r = x.sum(axis=0)
    R = np.linalg.norm(r)
    return r / R, R


def cox_K(k, lam_deg):
    """Cox (1970) transfer of within-site direction precision k to pole space at paleolatitude lam."""
    s2 = np.sin(np.asarray(lam_deg, float) * D2R) ** 2
    return np.asarray(k, float) / ((5.0 + 18.0 * s2 + 9.0 * s2 ** 2) / 8.0)


def iter_cutoff(vx, mode):
    """Indices kept after iterative trimming of VGP unit vectors vx (already aligned).

    mode: None (keep all), 'vd' (Vandamme 1994: A = 1.8 S + 5), or a float (fixed angle).
    The VGP farthest from the current Fisher mean is removed one at a time; the mean is recomputed.
    Returns boolean mask, final cutoff angle used (nan if None).
    """
    keep = np.ones(len(vx), bool)
    A = np.nan
    while True:
        m, _ = fisher_mean(vx[keep])
        dl = angle(vx[keep], m)
        nk = keep.sum()
        if mode is None or nk < 3:
            break
        S = np.sqrt(np.sum(dl ** 2) / (nk - 1))
        A = 1.8 * S + 5.0 if mode == "vd" else float(mode)
        j = np.argmax(dl)
        if dl[j] <= A:
            break
        idx = np.flatnonzero(keep)
        keep[idx[j]] = False
    return keep, A


def dataset_stats(slat, slon, dec, inc, k, n, cutoff=45.0, need_dir=True):
    """Dispersion statistics for one data set (one cluster) of site-level entries.

    Returns dict with N kept, S (total VGP dispersion), Sb (within-site corrected; D19 eq. 3),
    lam (paleolatitude, deg, from mean pole and mean site location, D19), and direction-space
    s, sb and lam_inc (paleolatitude from mean inclination, tan I = 2 tan lam).
    Sb**2 < 0 is reported as Sb = 0 with flag neg=True.
    """
    slat = np.asarray(slat, float); slon = np.asarray(slon, float)
    dec = np.asarray(dec, float); inc = np.asarray(inc, float)
    k = np.asarray(k, float); n = np.asarray(n, float)
    plat, plon = vgp(slat, slon, dec, inc)
    vx = ll2xyz(plat, plon)
    vx = align(vx, principal_axis(vx))
    keep, A = iter_cutoff(vx, cutoff)
    v = vx[keep]
    N = len(v)
    m, R = fisher_mean(v)
    dl = angle(v, m)
    S2 = np.sum(dl ** 2) / (N - 1)
    sx = ll2xyz(slat[keep], slon[keep])
    lam_site = 90.0 - angle(sx, m)
    Kw = cox_K(k[keep], lam_site)
    Sw2n = (81.0 ** 2 / Kw) / n[keep]
    Sb2 = S2 - np.mean(Sw2n)
    smean, _ = fisher_mean(ll2xyz(slat, slon))
    lam = 90.0 - angle(smean, m)
    out = dict(N=N, N_in=len(vx), cutoff_angle=A, S=np.sqrt(S2), Sb=np.sqrt(max(Sb2, 0.0)), neg=bool(Sb2 < 0),
               lam=lam, plat=xyz2ll(m)[0], plon=xyz2ll(m)[1], Kpole=(N - 1) / (N - R) if N > R else np.inf,
               swn=np.sqrt(np.mean(81.0 ** 2 / k[keep] / n[keep])))
    if need_dir:
        dx = dir2xyz(dec[keep], inc[keep])
        dx = align(dx, principal_axis(dx))
        dm, Rd = fisher_mean(dx)
        dd = angle(dx, dm)
        s2 = np.sum(dd ** 2) / (N - 1)
        sb2 = s2 - np.mean((81.0 ** 2 / k[keep]) / n[keep])
        I = abs(xyz2dir(dm)[1])
        lam_inc = np.arctan(0.5 * np.tan(I * D2R)) / D2R
        out.update(s=np.sqrt(s2), sb=np.sqrt(max(sb2, 0.0)), sneg=bool(sb2 < 0), lam_inc=lam_inc, mean_inc=I)
    return out


def watson_F_same(n1, R1, u1, n2, R2, u2, alpha=0.05):
    """Equal-kappa F test for a common mean of two Fisher samples (Watson 1956; McFadden & Lowes 1981).
    Returns True if the null of a common mean is NOT rejected at level alpha."""
    N = n1 + n2
    R = np.linalg.norm(R1 * u1 + R2 * u2)
    denom = N - R1 - R2
    if denom <= 0:
        return bool(R >= R1 + R2 - 1e-12)
    F = (N - 2.0) * (R1 + R2 - R) / denom
    return bool(F < stats.f.ppf(1 - alpha, 2, 2 * (N - 2)))


def sc_group(dec, inc, k, n, alpha=0.05):
    """Greedy serial-correlation grouping of consecutive site means (in the given order).

    Each site is converted to a sample-level resultant R_i = n_i - (n_i - 1)/k_i along its mean.
    A site joins the current group if the equal-kappa F test does not reject a common mean between
    the site and the current group (group resultant = vector sum). Returns group labels (0..G-1).
    """
    dec = np.asarray(dec, float); inc = np.asarray(inc, float)
    k = np.asarray(k, float); n = np.asarray(n, float)
    u = dir2xyz(dec, inc)
    R = n - (n - 1.0) / k
    lab = np.zeros(len(u), int)
    g = 0
    gvec = R[0] * u[0]; gn = n[0]
    for i in range(1, len(u)):
        gR = np.linalg.norm(gvec)
        if watson_F_same(gn, gR, gvec / gR, n[i], R[i], u[i], alpha):
            gvec = gvec + R[i] * u[i]; gn += n[i]
        else:
            g += 1
            gvec = R[i] * u[i]; gn = n[i]
        lab[i] = g
    return lab


def merge_groups(df, lab, cols=("dec", "inc", "k", "n", "lat", "lon")):
    """Collapse rows of df sharing a label into one entry: direction = sum of sample resultants,
    n = sum n, k = (n-1)/(n-R), location = vector mean of site locations."""
    rows = []
    u = dir2xyz(df["dec"].values, df["inc"].values)
    R = df["n"].values - (df["n"].values - 1.0) / df["k"].values
    sx = ll2xyz(df["lat"].values, df["lon"].values)
    for g in np.unique(lab):
        j = np.flatnonzero(lab == g)
        if len(j) == 1:
            r = df.iloc[j[0]].to_dict(); r["n_merged"] = 1
            rows.append(r); continue
        vec = (R[j, None] * u[j]).sum(0)
        Rg = np.linalg.norm(vec); ng = df["n"].values[j].sum()
        d, i = xyz2dir(vec)
        la, lo = xyz2ll(sx[j].sum(0))
        r = df.iloc[j[0]].to_dict()
        r.update(dec=float(d), inc=float(i), n=float(ng), k=float((ng - 1) / (ng - Rg)) if ng > Rg else 1e6,
                 lat=float(la), lon=float(lo), n_merged=len(j))
        rows.append(r)
    import pandas as pd
    return pd.DataFrame(rows)


# ---------------- Model fits -----------------

def modelG(lam, a, b):
    return np.sqrt(a ** 2 + (b * np.asarray(lam, float)) ** 2)


def fitG(lam, S, w=None):
    """Least-squares Model G fit (a>=0, b>=0); unweighted unless weights w (1/var) given."""
    from scipy.optimize import least_squares
    lam = np.abs(np.asarray(lam, float)); S = np.asarray(S, float)
    sw = np.ones_like(S) if w is None else np.sqrt(np.asarray(w, float))
    best = None
    for a0, b0 in [(10, 0.2), (15, 0.01), (5, 0.3), (20, 0.0)]:
        r = least_squares(lambda p: sw * (modelG(lam, p[0], p[1]) - S), x0=[a0, b0],
                          bounds=([0, 0], [80, 3]), method="trf", xtol=1e-12, ftol=1e-12)
        if best is None or r.cost < best.cost:
            best = r
    a, b = best.x
    rss = float(np.sum((sw * (modelG(lam, a, b) - S)) ** 2))
    return float(a), float(b), rss


def modelA(lam, s0):
    return s0 / np.sqrt(1 + 3 * np.sin(np.asarray(lam, float) * D2R) ** 2)


def fitA(lam, s):
    lam = np.abs(np.asarray(lam, float)); s = np.asarray(s, float)
    f = 1 / np.sqrt(1 + 3 * np.sin(lam * D2R) ** 2)
    s0 = float(np.sum(f * s) / np.sum(f * f))
    return s0, float(np.sum((s - s0 * f) ** 2))


def fitLin(lam, s):
    X = np.column_stack([np.ones(len(lam)), np.abs(lam)])
    c, *_ = np.linalg.lstsq(X, s, rcond=None)
    return c, float(np.sum((s - X @ c) ** 2))


class GridG:
    """Fast vectorized Model G fits on a fixed (a,b) grid for many label vectors at once."""

    def __init__(self, lam, S, a_max=30.0, da=0.1, b_max=0.6, db=0.002):
        self.a = np.arange(0, a_max + 1e-9, da)
        self.b = np.arange(0, b_max + 1e-9, db)
        A, B = np.meshgrid(self.a, self.b, indexing="ij")
        self.A = A.ravel(); self.B = B.ravel()
        lam = np.abs(np.asarray(lam, float)); S = np.asarray(S, float)
        g = np.sqrt(self.A[None, :] ** 2 + (self.B[None, :] * lam[:, None]) ** 2)  # n x G
        self.g = g.astype(np.float64); self.g2 = (g ** 2)
        self.S = S; self.S2 = S ** 2

    def fit(self, M):
        """M: (P, n) 0/1 membership. Returns a, b, rss arrays (P,)."""
        M = np.asarray(M, float)
        ss = (M @ self.S2)[:, None] - 2.0 * ((M * self.S) @ self.g) + M @ self.g2
        j = np.argmin(ss, axis=1)
        return self.A[j], self.B[j], ss[np.arange(len(j)), j]


def holm(p):
    p = np.asarray(p, float); m = len(p)
    o = np.argsort(p); adj = np.empty(m)
    run = 0.0
    for r, i in enumerate(o):
        run = max(run, (m - r) * p[i]); adj[i] = min(1.0, run)
    return adj
