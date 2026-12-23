"""Load the raw public files into one standardized site-level table (no dispersion computed here).

Columns: source, cluster, site, order, lat, lon, dec, inc, k, n, dc, polarity, age, age_low, age_high,
ref, kind ('flow' or 'DG' for author-defined directional groups in the MagIC Lhuillier files).
"""
import io
import os
import numpy as np
import pandas as pd

W = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(W, "data")


def magic_tables(path):
    out = {}
    for blk in open(path, encoding="utf-8").read().split(">>>>>>>>>>"):
        lines = blk.strip("\n").split("\n")
        if not lines or not lines[0].startswith("tab"):
            continue
        out[lines[0].split("\t")[1].strip()] = pd.read_csv(io.StringIO("\n".join(lines[1:])), sep="\t",
                                                            low_memory=False)
    return out


def load_d19():
    d = pd.read_excel(os.path.join(DATA, "doubrovine2019", "Table_S1.xlsx"), header=0)
    d = d.loc[:, ~d.columns.astype(str).str.startswith("Unnamed")]
    t = pd.read_excel(os.path.join(DATA, "doubrovine2019", "Table_S2.1.xlsx"), header=0)
    nominal = dict(zip(t["DSID"], t["Age"]))
    out = pd.DataFrame(dict(
        source="D19", cluster=d["DSID"].astype(str), site=d["site"].astype(str), order=np.arange(len(d)),
        lat=d["lat"].astype(float), lon=d["lon"].astype(float), dec=d["dir_dec"].astype(float),
        inc=d["dir_inc"].astype(float), k=d["dir_k"].astype(float), n=d["dir_n_samples"].astype(float),
        dc=d["dc"].astype(float), polarity=d["dir_polarity"].astype(str),
        age=d["DSID"].map(nominal).astype(float), age_low=d["age_low"].astype(float),
        age_high=d["age_high"].astype(float), ref=d["reference"].astype(str), kind="site",
        name=d["location"].astype(str), vgp_lat_pub=pd.to_numeric(d["vgp_lat"], errors="coerce"),
        vgp_lon_pub=pd.to_numeric(d["vgp_lon"], errors="coerce")))
    return out


# ---- Revision 1 (post hoc, in response to review): PSV10 clusters by citation and coordinates ----
# v1 used the MagIC 'location' field alone as the PSV10 cluster and kept every row. Revision 1 (all four steps are
# re-checked against the original-study MagIC files by code/tests_unit.py and recorded in revision/checks.json):
# "lon":  longitudes shown wrong (sign) in MagIC 19621 v5 are corrected from the original-study MagIC contributions;
# "move": a row whose citation differs from the citation of its MagIC location (locations table) is moved to the
#         location of the same citation that holds the nearest correctly labelled site (great-circle distance);
# "cb04": site 1777 (CB04) has a longitude that is wrong but cannot be corrected from a stated value: flagged and
#         excluded (sensitivity S18 uses the inferred longitude PSV10_CB04_LON_INFERRED);
# "sc":   the 74 'SC-' rows are PSV10's serial-correlation composites of member flows that are also rows of the same
#         location; a composite is dropped when every listed member is present as a separate row (v1 counted those
#         flows twice); the pre-specified F-test grouping is then applied to the member flows as for every source.
PSV10_FIXES = ("lon", "move", "cb04", "sc")
PSV10_LON_NEGATE = {
    "46": "Michalk et al. 2013 (doi:10.1002/jgrb.50214), trans-Mexican volcanic belt: MagIC 19145 site lons = 360 - PSV10 lon",
    "19": "Di Chiara et al. 2014 (doi:10.1130/B30933.1), Faial, Azores: MagIC 16342 site lons = 360 - PSV10 lon; "
          "MagIC 19621 locations table lon 331.22",
}
PSV10_CB04 = ("35", "1777", "CB04")  # (location, site, site_alternatives)
PSV10_CB04_LON_INFERRED = 255.354
PSV10_CB04_NOTE = ("CB04, Petronille et al. 2005 (doi:10.1029/2004JB003321), Ceboruco-San Pedro field: lon 219.354 in PSV10 "
                   "and in the original MagIC 18675; not a sign or 0-360 error (360 - 219.354 = 140.646 is the same point); "
                   "the authors' VGP in MagIC 18675 (-86.5, 66.6) needs a site lon near 255.4 (other 16 sites 255.05-255.64 E); "
                   "255.354 (104.646 W stored as 140.646 W, digit transposition) is inferred, not stated. Flagged and excluded; "
                   "inferred lon only in sensitivity S18.")
_MONTH = {m: i + 1 for i, m in enumerate(["Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"])}


def psv10_tables():
    T = magic_tables(os.path.join(DATA, "magic_19621", "19621", "magic_contribution_19621.txt"))
    return T["sites"].reset_index(drop=True), T["locations"]


def _undate(name):
    """Undo spreadsheet date conversion of flow names in MagIC 19621 (e.g. '4-Jan' was '1-4', '1-Sep' was '9-1')."""
    a, _, b = name.partition("-")
    return f"{_MONTH[b]}-{a}" if a.isdigit() and b in _MONTH else name


def psv10_sc_composites(s):
    """Rows of MagIC 19621 'SC-' composites whose every listed member flow is also a separate row of the same
    location (names compared after _undate). Returns (drop mask, audit)."""
    site = s["site"].astype(str); loc = s["location"].astype(str); alt = s["site_alternatives"].fillna("").astype(str)
    is_sc = site.str.startswith("SC-").values
    names = {}
    for l, a in zip(loc[~is_sc], alt[~is_sc]):
        names.setdefault(l, set()).update(_undate(x) for x in a.split(":"))
    drop = np.zeros(len(s), bool); kept = []; n_mem = 0
    for i in np.flatnonzero(is_sc):
        mem = [_undate(x) for x in alt[i].split(":")]
        miss = [x for x in mem if x not in names.get(loc[i], set())]
        n_mem += len(mem)
        if miss:
            kept.append(dict(site=site[i], location=loc[i], members=alt[i], missing=miss))
        else:
            drop[i] = True
    audit = dict(n_sc_rows=int(is_sc.sum()), n_locations_with_sc=int(loc[is_sc].nunique()), n_listed_members=n_mem,
                 n_dropped=int(drop.sum()), kept=kept,
                 rule="drop an SC- composite when every listed member flow is a separate row of the same location "
                      "(flow names compared after undoing spreadsheet date conversion, e.g. '4-Jan' = '1-4'); keep it otherwise")
    return drop, audit


def psv10_cluster_labels(s, L, fixes=PSV10_FIXES):
    """Revision-1 PSV10 location label and longitude per row of the MagIC 19621 sites table.
    Returns (labels, lon, audit) where audit lists every longitude correction and every moved row."""
    from pmag import ll2xyz, angle
    loc = s["location"].astype(str).copy(); cit = s["citations"].astype(str)
    lon = s["lon"].astype(float).copy(); site = s["site"].astype(str)
    audit = dict(lon_corrections=[], moves=[])
    if "lon" in fixes:
        for l, why in PSV10_LON_NEGATE.items():
            m = (loc == l).values
            new = np.mod(360.0 - lon[m], 360.0)
            audit["lon_corrections"].append(dict(location=l, n_rows=int(m.sum()), rule="lon -> 360 - lon",
                                                 lon_before=[float(lon[m].min()), float(lon[m].max())],
                                                 lon_after=[float(new.min()), float(new.max())], evidence=why))
            lon[m] = new
    if "move" not in fixes:
        return loc, lon, audit
    loc_cit = dict(zip(L["location"].astype(str), L["citations"].astype(str)))
    native = (cit.values == loc.map(loc_cit).values)
    x = ll2xyz(s["lat"].astype(float).values, lon.values)
    for i in np.flatnonzero(~native):
        cands = sorted(l for l, c in loc_cit.items() if c == cit[i])
        dist = {l: float(angle(x[native & (loc.values == l)], x[i]).min()) for l in cands}
        best = min(dist, key=dist.get)
        audit["moves"].append(dict(row=int(i), site=site[i], citation=cit[i], from_location=loc[i], to_location=best,
                                   nearest_site_distance_deg=dist))
        loc[i] = best
    return loc, lon, audit


def load_psv10(fixes=PSV10_FIXES):
    s, L = psv10_tables()
    loc, lon, _ = psv10_cluster_labels(s, L, fixes)
    alt = dict(zip(L["location"].astype(str), L["location_alternatives"].astype(str)))
    mc = s["method_codes"].astype(str)
    dc = np.where(mc.str.contains("LP-DC5"), 5, np.where(mc.str.contains("LP-DC4"), 4, np.nan))
    flag = np.full(len(s), "", dtype=object)
    if "cb04" in fixes:
        m = ((s["location"].astype(str) == PSV10_CB04[0]) & (s["site"].astype(str) == PSV10_CB04[1])
             & (s["site_alternatives"].astype(str) == PSV10_CB04[2])).values
        assert m.sum() == 1
        flag[m] = "CB04_lon_unverified"
    out = pd.DataFrame(dict(
        source="PSV10", cluster="PSV10-" + loc, site=s["site"].astype(str),
        order=np.arange(len(s)), lat=s["lat"].astype(float), lon=lon,
        dec=s["dir_dec"].astype(float), inc=s["dir_inc"].astype(float), k=s["dir_k"].astype(float),
        n=s["dir_n_samples"].astype(float), dc=dc, polarity="", age=s["age"].astype(float),
        age_low=s["age_low"], age_high=s["age_high"], ref=s["citations"].astype(str), kind="site",
        name=loc.map(alt), flag=flag))
    if "sc" in fixes:
        out = out[~psv10_sc_composites(s)[0]]
    return out


def load_lhuillier(cid):
    T = magic_tables(os.path.join(DATA, f"magic_{cid}", cid, f"magic_contribution_{cid}.txt"))
    s = T["sites"]
    name = {"20193": "Kupol (Lhuillier et al. 2024)", "20245": "Valunistoye (Lhuillier et al. 2025)"}[cid]
    kind = np.where(s["site"].astype(str).str.startswith("DG"), "DG", "flow")
    out = pd.DataFrame(dict(
        source=f"MagIC{cid}", cluster=f"MagIC-{cid}", site=s["site"].astype(str), order=np.arange(len(s)),
        lat=s["lat"].astype(float), lon=s["lon"].astype(float), dec=s["dir_dec"].astype(float),
        inc=s["dir_inc"].astype(float), k=s["dir_k"].astype(float), n=s["dir_n_samples"].astype(float),
        dc=np.nan, polarity=s.get("dir_polarity", pd.Series([""] * len(s))).astype(str),
        age=s["age"].astype(float), age_low=s["age_low"].astype(float), age_high=s["age_high"].astype(float),
        ref={"20193": "10.1029/2023JB027550", "20245": "10.1029/2024JB030928"}[cid], kind=kind,
        name=name, section=s["location"].astype(str), vgp_lat_pub=s["vgp_lat"], vgp_lon_pub=s["vgp_lon"]))
    return out


# ---- Revision 1 (post hoc, in response to review): Engbers et al. 2024 PSVP database, MagIC 20507 ----
# Cluster = (location, citation) of the MagIC sites table. Longitudes shown wrong (sign) are corrected:
E24_LON_NEGATE = {
    "Cordillera": "Wynne et al. 1998 (doi:10.1139/e98-014), Carmacks Group, northern Canadian Cordillera (country "
                  "'Canada'): MagIC 17586 places it at 62.0 N, 223.0 E; MagIC 20507 site lons 136.27-138.10 E",
    "Montana": "Gunderson & Sheriff 1991 (doi:10.1029/90JB01963), Adel Mountains, west central Montana (country "
               "'United States of America'): D19 Table S1 sites of the same study (NPW17-41) lie at 248.0-248.3 E; "
               "MagIC 20507 site lons 111.76-111.98 E",
}


def load_engbers():
    T = magic_tables(os.path.join(DATA, "magic_20507", "20507", "magic_contribution_20507.txt"))
    s = T["sites"].reset_index(drop=True)
    loc = s["location"].astype(str); cit = s["citations"].astype(str)
    lon = s["lon"].astype(float).copy()
    for l in E24_LON_NEGATE:
        m = (loc == l).values
        lon[m] = np.mod(360.0 - lon[m], 360.0)
    out = pd.DataFrame(dict(
        source="MagIC20507", cluster="E24-" + loc + " | " + cit.str.split(" : ").str[0], site=s["site"].astype(str),
        order=np.arange(len(s)), lat=s["lat"].astype(float), lon=lon, dec=s["dir_dec"].astype(float),
        inc=s["dir_inc"].astype(float), k=s["dir_k"].astype(float), n=s["dir_n_samples"].astype(float), dc=np.nan,
        polarity="", age=s["age"].astype(float), age_low=np.nan, age_high=np.nan, ref=cit, kind="site", name=loc,
        vgp_lat_pub=s["vgp_lat"], vgp_lon_pub=s["vgp_lon"]))
    return out


def load_all():
    return pd.concat([load_d19(), load_psv10(), load_lhuillier("20193"), load_lhuillier("20245"), load_engbers()],
                     ignore_index=True)


if __name__ == "__main__":
    a = load_all()
    print(a.groupby("source").size())
