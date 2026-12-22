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


def load_psv10():
    T = magic_tables(os.path.join(DATA, "magic_19621", "19621", "magic_contribution_19621.txt"))
    s = T["sites"]; L = T["locations"]
    alt = dict(zip(L["location"].astype(str), L["location_alternatives"].astype(str)))
    mc = s["method_codes"].astype(str)
    dc = np.where(mc.str.contains("LP-DC5"), 5, np.where(mc.str.contains("LP-DC4"), 4, np.nan))
    out = pd.DataFrame(dict(
        source="PSV10", cluster="PSV10-" + s["location"].astype(str), site=s["site"].astype(str),
        order=np.arange(len(s)), lat=s["lat"].astype(float), lon=s["lon"].astype(float),
        dec=s["dir_dec"].astype(float), inc=s["dir_inc"].astype(float), k=s["dir_k"].astype(float),
        n=s["dir_n_samples"].astype(float), dc=dc, polarity="", age=s["age"].astype(float),
        age_low=s["age_low"], age_high=s["age_high"], ref=s["citations"].astype(str), kind="site",
        name=s["location"].astype(str).map(alt)))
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


def load_all():
    return pd.concat([load_d19(), load_psv10(), load_lhuillier("20193"), load_lhuillier("20245")],
                     ignore_index=True)


if __name__ == "__main__":
    a = load_all()
    print(a.groupby("source").size())
