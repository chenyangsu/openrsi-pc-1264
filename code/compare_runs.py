"""Revision 1 reproducibility check: compare every output file under results/, notes/ and revision/ of two runs.
Usage: python -I code/compare_runs.py <dir A> <dir B>. Writes <dir A>/revision/reproducibility.json.
JSON files are compared after parsing, ignoring 'runtime_s' fields; PDF files after removing /CreationDate and /ModDate;
every other file byte for byte. revision/reproducibility.json and revision/checks.json's 'reproducibility' entry are skipped.
"""
import json, os, re, sys

A, B = (os.path.abspath(x) for x in sys.argv[1:3])
SKIP = {os.path.join("revision", "reproducibility.json")}


def strip(o):
    if isinstance(o, dict):
        return {k: strip(v) for k, v in o.items() if k not in ("runtime_s", "reproducibility")}
    if isinstance(o, list):
        return [strip(v) for v in o]
    return o


def first_diff(a, b, path=""):
    if type(a) != type(b):
        return path or "<root>"
    if isinstance(a, dict):
        for k in sorted(set(a) | set(b)):
            if k not in a or k not in b:
                return f"{path}.{k}"
            d = first_diff(a[k], b[k], f"{path}.{k}")
            if d:
                return d
        return None
    if isinstance(a, list):
        if len(a) != len(b):
            return f"{path}[len]"
        for i, (x, y) in enumerate(zip(a, b)):
            d = first_diff(x, y, f"{path}[{i}]")
            if d:
                return d
        return None
    return None if a == b else (path or "<root>")


def files(root):
    out = set()
    for sub in ("results", "notes", "revision"):
        for dp, _, fs in os.walk(os.path.join(root, sub)):
            for f in fs:
                out.add(os.path.relpath(os.path.join(dp, f), root))
    return out - SKIP


fa, fb = files(A), files(B)
rows = {}
for rel in sorted(fa | fb):
    if rel not in fa or rel not in fb:
        rows[rel] = "missing in " + ("first" if rel not in fa else "second") + " run"; continue
    pa, pb = os.path.join(A, rel), os.path.join(B, rel)
    ba, bb = open(pa, "rb").read(), open(pb, "rb").read()
    if ba == bb:
        rows[rel] = "identical bytes"; continue
    if rel.endswith(".json"):
        d = first_diff(strip(json.loads(ba)), strip(json.loads(bb)))
        rows[rel] = "identical after ignoring runtime_s" if d is None else f"DIFFERS at {d}"
    elif rel.endswith(".pdf"):
        pat = re.compile(rb"/(CreationDate|ModDate) \(D:[^)]*\)")
        rows[rel] = "identical after removing PDF dates" if pat.sub(b"", ba) == pat.sub(b"", bb) else "DIFFERS"
    else:
        rows[rel] = "DIFFERS"
bad = {k: v for k, v in rows.items() if v.startswith("DIFFERS") or v.startswith("missing")}
out = dict(first_run="project folder", second_run="fresh copy rerun from scratch (code/run_all.sh)",
           n_files=len(rows), n_identical_bytes=sum(v == "identical bytes" for v in rows.values()),
           n_identical_after_ignoring_runtime_or_pdf_dates=sum(v.startswith("identical after") for v in rows.values()),
           n_differing=len(bad), differing=bad, files=rows)
os.makedirs(os.path.join(A, "revision"), exist_ok=True)
json.dump(out, open(os.path.join(A, "revision", "reproducibility.json"), "w"), indent=1)
print(json.dumps({k: out[k] for k in ("n_files", "n_identical_bytes", "n_identical_after_ignoring_runtime_or_pdf_dates", "n_differing")}),
      json.dumps(bad, indent=1))
