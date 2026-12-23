"""Fetch every input from its official source and check sha256 against data/*/SOURCE.txt.

Usage: python -I code/download_data.py [target_dir]   (default: <W>/data)
Uses curl via subprocess. MagIC zips are rebuilt per request (their hash changes), so the
contained .txt file is checked instead; the NVA (UiO) zip is a stored object and is checked directly.
"""
import hashlib, json, os, subprocess, sys, zipfile

W = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
REF = os.path.join(W, "data")
NVA_PUB = "0198cc439b87-78dd7df6-25ed-4f6d-ae7f-e4a076161950"
NVA_FILE = "b70f9545-11f2-4bf4-8722-e6f12e8c1332"


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def expected(sub):
    out = {}
    for line in open(os.path.join(REF, sub, "SOURCE.txt"), encoding="utf-8"):
        parts = line.split()
        if len(parts) >= 2 and len(parts[0]) == 64 and all(c in "0123456789abcdef" for c in parts[0]):
            out[parts[1]] = parts[0]
    return out


def curl(url, out):
    subprocess.run(["curl", "-sS", "-L", "--fail", "--retry", "3", "-o", out, url], check=True)


def main(target):
    ok = True
    # 1. Doubrovine et al. 2019 tables (NVA / UiO deposit)
    d = os.path.join(target, "doubrovine2019"); os.makedirs(d, exist_ok=True)
    meta = os.path.join(d, "_filelink.json")
    curl(f"https://api.nva.unit.no/publication/{NVA_PUB}/filelink/{NVA_FILE}", meta)
    url = json.load(open(meta))["id"]; os.remove(meta)
    z = os.path.join(d, "doubrovine2019_tables.zip"); curl(url, z)
    with zipfile.ZipFile(z) as zf:
        for name in zf.namelist():
            if name.endswith(".xlsx") and "/" not in name:
                zf.extract(name, d)
    exp = expected("doubrovine2019")
    for name, h in exp.items():
        got = sha(os.path.join(d, name)); good = got == h; ok &= good
        print(("OK  " if good else "BAD ") + f"doubrovine2019/{name}")
    # 2. MagIC contributions. 19621 PSV10, 20193 Kupol, 20245 Valunistoye; revision 1 (post hoc, in response
    # to review): 20507 Engbers et al. 2024 PSVP database; 19145, 18675, 16342, 17586 = original-study
    # contributions used only as evidence for the site-coordinate checks (code/tests_unit.py, code/revision.py).
    for cid in ["19621", "20193", "20245", "20507", "19145", "18675", "16342", "17586"]:
        d = os.path.join(target, f"magic_{cid}"); os.makedirs(d, exist_ok=True)
        z = os.path.join(d, f"magic_contribution_{cid}.zip")
        curl(f"https://api.earthref.org/v1/MagIC/download?id={cid}", z)
        inner = f"{cid}/magic_contribution_{cid}.txt"
        with zipfile.ZipFile(z) as zf:
            assert inner in zf.namelist(), zf.namelist()
            zf.extract(inner, d)
        h = expected(f"magic_{cid}")[inner]
        got = sha(os.path.join(d, inner)); good = got == h; ok &= good
        print(("OK  " if good else "BAD ") + f"magic_{cid}/{inner}" + ("" if good else f" got {got}"))
        print(f"    (zip hash not checked: rebuilt per request; got {sha(z)[:12]}...)")
    print("ALL HASHES MATCH" if ok else "HASH MISMATCH")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(os.path.abspath(sys.argv[1]) if len(sys.argv) > 1 else REF))
