"""Collect named numbers from results/raw_*.json into results/results.json.
Revision 1: values are written as computed (v1 rounded to 3-4 significant figures); the sig argument of r() is kept
only so that the call sites are unchanged."""
import hashlib, json, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pmag
from load_data import W

R = os.path.join(W, "results")
ld = lambda n: json.load(open(os.path.join(R, n)))
main, ctl, sens, pw, exp_, val, sb = (ld("raw_main.json"), ld("raw_controls.json"), ld("raw_sens.json"), ld("raw_power.json"),
                                      ld("raw_explore.json"), ld("validation.json"), ld("raw_sens_boot.json"))


def r(x, sig=4):
    if x is None or (isinstance(x, float) and not np.isfinite(x)):
        return None
    if isinstance(x, (list, tuple)):
        return [r(v, sig) for v in x]
    if isinstance(x, (bool, str, int)) and not isinstance(x, float):
        return x
    return float(x)


def mc_se(tests, P):
    """Monte Carlo standard errors of the permutation p-values (binomial, sqrt(p(1-p)/P)) and of the Holm-adjusted
    p-values (multiplier times the SE of the raw p that sets the adjusted value; 0 when the adjusted p is capped at 1)."""
    se = lambda p: float(np.sqrt(p * (1 - p) / P))
    out = {c: {"joint": se(t["p_joint"]), "ref": se(t["p_ref"]), "dir": se(t["p_dir"])} for c, t in tests.items() if t}
    for fam, keys in (("vgp", ("p_joint", "p_ref")), ("dir", ("p_dir",))):
        items = [(c, k, tests[c][k]) for c in tests if tests[c] for k in keys]
        m = len(items); order = np.argsort([x[2] for x in items], kind="stable")
        run, arg = -1.0, None
        for rank, i in enumerate(order):
            v = (m - rank) * items[i][2]
            if v > run:
                run, arg = v, (m - rank, items[i][2])
            c, k, _ = items[i]
            out[c][k.replace("p_", "") + "_holm"] = 0.0 if run >= 1.0 else float(arg[0] * se(arg[1]))
    return out


lam_ref = main["lam_ref"]
F = main["fits"]
out = {"problem": "PC-1264", "prespec_sha256": hashlib.sha256(open(os.path.join(R, "prespec.json"), "rb").read()).hexdigest(),
       "units": "degrees for a, S, s, s0, lambda and differences; b dimensionless (deg/deg); c1 deg per deg latitude",
       "primary_config": "n>=4, k>=50, F-test serial-correlation grouping, N>=10 per data set, fixed 45 deg VGP cutoff; D19 windows; Model G by unweighted LS",
       "lambda_ref_deg": r(lam_ref)}
iv_out = {}
for iv in ["CNS", "PRE", "POST", "RECENT"]:
    f = F[iv]
    iv_out[iv] = {"n_datasets": f["n"], "n_sites_passing_criteria": f["n_sites"], "n_units_after_sc": f["n_entries_after_sc"],
                  "N_after_cutoff": f["N_after_cutoff"], "lambda_range_deg": r(f["lam_range"], 3), "n_datasets_N_lt_25": f["n_clusters_N_lt_25"],
                  "a_deg": r(f["a"]), "a_ci95_two_stage": r(f["a_ci95_two_stage"]), "a_ci95_cluster_only": r(f["a_ci95_cluster_only"]),
                  "b": r(f["b"]), "b_ci95_two_stage": r(f["b_ci95_two_stage"]), "b_ci95_cluster_only": r(f["b_ci95_cluster_only"]),
                  "S_at_lambda_ref_deg": r(f["S_ref"]), "S_at_lambda_ref_ci95_two_stage": r(f["S_ref_ci95_two_stage"]),
                  "modelG_rms_deg": r(f["rms"]),
                  "modelA_s0_deg": r(f["s0"]), "modelA_s0_ci95_two_stage": r(f["s0_ci95_two_stage"]),
                  "dir_linear_slope_c1": r(f["c1"]), "dir_linear_slope_ci95_two_stage": r(f["c1_ci95_two_stage"])}
# post hoc descriptive: S(90)/S(0) = sqrt(1 + (90 b / a)^2)
zb = np.load(os.path.join(W, "work", "intervalboot_primary.npz"))
for iv in ["CNS", "PRE", "RECENT"]:
    bt = zb[f"two_stage_{iv}"]
    rat = np.sqrt(1 + (90 * bt[:, 1] / np.maximum(bt[:, 0], 1e-9)) ** 2)
    iv_out[iv]["posthoc_S90_over_S0"] = r(float(np.sqrt(1 + (90 * F[iv]["b"] / F[iv]["a"]) ** 2)))
    iv_out[iv]["posthoc_S90_over_S0_ci95_two_stage"] = r([float(np.percentile(rat, 2.5)), float(np.percentile(rat, 97.5))])
out["intervals"] = iv_out
cmp = {}
for c, lab in [("C1", "CNS minus pre-CNS"), ("C2", "CNS minus PSV10 0-10 Ma"), ("C3", "CNS minus post-CNS")]:
    d = F["diff"][c]; t = main["tests"][c]
    cmp[c] = {"label": lab, "n_datasets": [t["nA"], t["nB"]],
              "dS_ref_deg": r(d["dS_ref"]), "dS_ref_ci95_two_stage": r(d["dS_ref_ci95_two_stage"]), "dS_ref_ci95_cluster_only": r(d["dS_ref_ci95_cluster_only"]),
              "da_deg": r(d["da"]), "da_ci95_two_stage": r(d["da_ci95_two_stage"]), "db": r(d["db"]), "db_ci95_two_stage": r(d["db_ci95_two_stage"]),
              "ds0_deg": r(d["ds0"]), "ds0_ci95_two_stage": r(d["ds0_ci95_two_stage"]), "dc1": r(d["dc1"]), "dc1_ci95_two_stage": r(d["dc1_ci95_two_stage"]),
              "F_joint": r(t["F_joint"]), "p_joint_perm": r(t["p_joint"], 3), "p_joint_holm": r(t["p_joint_holm"], 3),
              "p_ref_perm": r(t["p_ref"], 3), "p_ref_holm": r(t["p_ref_holm"], 3),
              "F_dir": r(t["F_dir"]), "p_dir_perm": r(t["p_dir"], 3), "p_dir_holm": r(t["p_dir_holm"], 3),
              "prespecified_decision": t["decision"]}
out["comparisons"] = cmp
out["comparisons_mc_se"] = mc_se(main["tests"], main["n_perm"])
out["n_permutations"] = main["n_perm"]; out["n_bootstrap"] = main["B"]
out["negative_controls"] = {
    "NC1_random_splits_of_PSV10": {"n_splits": ctl["NC1_random_split"]["n_splits"], "group_sizes": ctl["NC1_random_split"]["sizes"],
                                   "type1_rate_alpha0.05": {k: r(v, 3) for k, v in ctl["NC1_random_split"]["reject_rate"].items()}},
    "NC2_latitude_matched_PSV10_pseudo_CNS": {"n_draws": ctl["NC2_latitude_matched"]["n_draws"],
                                              "rejection_rate_alpha0.05": {k: r(v, 3) for k, v in ctl["NC2_latitude_matched"]["reject_rate"].items()},
                                              "mean_dS_ref_deg": r(ctl["NC2_latitude_matched"]["dS_ref_mean"]), "sd_dS_ref_deg": r(ctl["NC2_latitude_matched"]["dS_ref_sd"])}}
pwo = {}
for c, v in pw.items():
    sc = v["scenarios"]
    def mde(key):
        for d in (1, 2, 3, 4, 5, 6):
            k = f"dS_{d}"
            if k in sc and sc[k][key] >= 0.8:
                return r(abs(sc[k]["true_dS_ref"]), 3)
        return "not reached (largest simulated |dS_ref| %.3g)" % max(abs(s["true_dS_ref"]) for k2, s in sc.items() if k2.startswith("dS"))
    def mdb(key):
        for x in (0.05, 0.1, 0.15):
            k = f"db_{x}"
            if k in sc and sc[k][key] >= 0.8:
                return x
        return ">0.15"
    pwo[c] = {"n_datasets": [v["nA"], v["nB"]], "tau2_deg2": r(v["tau2"], 3), "mean_sigma2_deg2": r(v["mean_sigma2"], 3),
              "size_at_null_alpha0.05": {"T_ref": r(sc["null_0.0"]["power_ref_a05"], 3), "T_joint": r(sc["null_0.0"]["power_joint_a05"], 3)},
              "min_dS_ref_deg_power0.8_T_ref_alpha0.05": mde("power_ref_a05"), "min_dS_ref_deg_power0.8_T_ref_alpha0.05_over_6": mde("power_ref_a05_6"),
              "min_db_power0.8_T_joint_alpha0.05": mdb("power_joint_a05"), "min_db_power0.8_T_joint_alpha0.05_over_6": mdb("power_joint_a05_6"),
              "power_table": {k: {kk: r(vv, 3) for kk, vv in s.items()} for k, s in sc.items()}}
out["power"] = pwo
so = {}
for k, v in sens.items():
    if "fits" in v:
        so[k] = {"n_datasets": {iv: v["fits"][iv].get("n") for iv in v["fits"]},
                 "a_b": {iv: [r(v["fits"][iv]["a"]), r(v["fits"][iv]["b"])] for iv in v["fits"] if "a" in v["fits"][iv]},
                 "dS_ref_deg": {c: r(d["dS_ref"]) for c, d in v["diffs"].items()},
                 "dS_ref_ci95_cluster_boot": {c: r(x["ci95_cluster_boot"]) for c, x in sb.get(k, {}).items()},
                 "p_perm": {c: {"joint": r(t["p_joint"], 3), "ref": r(t["p_ref"], 3), "dir": r(t["p_dir"], 3)} for c, t in v["tests"].items() if t},
                 "p_holm": {c: {"joint": r(t["p_joint_holm"], 3), "ref": r(t["p_ref_holm"], 3), "dir": r(t["p_dir_holm"], 3)} for c, t in v["tests"].items() if t},
                 "decision": {c: t["decision"] for c, t in v["tests"].items() if t},
                 "n_permutations": v.get("n_perm", main["n_perm"]),
                 "mc_se": mc_se(v["tests"], v.get("n_perm", main["n_perm"]))}
        if "posthoc" in v:
            so[k]["posthoc"] = v["posthoc"]
        if "E24_clusters" in v:
            so[k]["E24_clusters_in_window"] = v["E24_clusters"]
            so[k]["E24_n_added"] = int(sum(x["added"] for x in v["E24_clusters"].values()))
            so[k]["E24_duplicates_excluded"] = v["E24_duplicates_excluded"]
so["S12_weighted"] = {c: {"tau2_deg2": r(t["tau2"], 3), "dS_ref_deg": r(t["weighted_fit"]["dS_ref"]), "p_joint": r(t["p_joint"], 3), "p_ref": r(t["p_ref"], 3),
                          "p_joint_holm": r(t["p_joint_holm"], 3), "p_ref_holm": r(t["p_ref_holm"], 3)} for c, t in sens["S12_weighted"]["tests"].items()}
so["S13_leave_one_out"] = {c: {k: r(x, 3) if not isinstance(x, dict) else {kk: (r(vv, 3) if not isinstance(vv, str) else vv) for kk, vv in x.items()} for k, x in t.items()} for c, t in sens["S13_loo"].items()}
so["S14_common_latitude"] = {c: {"lambda_range_deg": r(t["lam_range"], 3), "n_datasets": [t["nA"], t["nB"]], "dS_ref_deg": r(t["dS_ref"]),
                                 "p_joint": r(t["p_joint"], 3), "p_ref": r(t["p_ref"], 3), "p_dir": r(t["p_dir"], 3)} for c, t in sens["S14_common_lat"]["tests"].items()}
out["sensitivities"] = so
out["exploratory_reversal_frequency"] = exp_
mg = val["D19_modelG"]
out["validation"] = {
    "D19_dataset_Sb_max_abs_diff_deg": {m: v["Sb_absdiff_max"] for m, v in val["D19_dataset_level"].items()},
    "D19_dataset_N_match": {m: f'{v["N_match"]}/{v["n_sets"]}' for m, v in val["D19_dataset_level"].items()},
    "D19_Table2_modelG_from_published_Sb": {k.replace("|pubvalues", ""): {"a": r(v["a"], 3), "b": r(v["b"], 3), "published": v["published_a_b"]}
                                             for k, v in mg.items() if k.endswith("pubvalues")},
    "D19_modelG_recomputed_Sb": {k.replace("|mine", ""): {"a": r(v["a"], 3), "b": r(v["b"], 3)} for k, v in mg.items() if k.endswith("mine")},
    "D19_NPW17-71_paleolatitude": "D19 Table S2 Lat 45.8 deg is inconsistent with its own mean inclination 73.8 deg (-> 59.9) and mean pole (-> 60.5); substituting 45.8 reproduces D19 Table 2 CNS 45-deg fit (11.15, 0.212)",
    "Lhuillier2025_Valunistoye_SB": {m: {"N": v["N"], "SB": r(v["SB_D19eq"], 3), "published": v["published"]} for m, v in val["Lhuillier_authors_DGs"]["20245"].items() if isinstance(v, dict)},
    "Lhuillier2024_Kupol_SB_45deg": {"N": val["Lhuillier_authors_DGs"]["20193"]["45.0"]["N"], "SB": r(val["Lhuillier_authors_DGs"]["20193"]["45.0"]["SB_D19eq"], 3),
                                     "published": val["Lhuillier_authors_DGs"]["20193"]["45.0"]["published"]}}
out["deviations_from_prespec"] = [
    "Site-bootstrap SEs for power and S12 weights use the 2000 site resamples of the main bootstrap (prespec: 500).",
    "Two-stage bootstrap draws, for each resampled data set, one of its 2000 precomputed site-level resamples at random (equivalent in distribution to fresh resampling).",
    "Power effect directions (not fixed in prespec): CNS S(lambda_ref) reduced via a; CNS b increased.",
    "S7 used 121.4 Ma as the GTS2020 CNS base; opened sources state 121 Ma; no data set has a nominal age in (121, 121.4], so the selection is identical.",
    "Revision 1 (post hoc, in response to review): PSV10 clusters are defined by citation and coordinates instead of the MagIC location field alone (prespec: cluster = MagIC location); the 21 Kenya rows (sites 1506-1526, doi:10.1029/2009GC002863) filed under location 2-Jan (Jan Mayen) moved to location 60-2.",
    "Revision 1 (post hoc, in response to review): PSV10 site longitudes corrected from the original-study MagIC contributions: location 46 (32 rows, MagIC 19145) and location 19 (12 rows, MagIC 16342; not in the review) lon -> 360 - lon.",
    "Revision 1 (post hoc, in response to review): PSV10 site 1777 (CB04, location 35) lon 219.354 (also in the original MagIC 18675; not a sign error) cannot be corrected from a stated value: flagged and excluded; S18 keeps it at the inferred 255.354.",
    "Revision 1 (post hoc; correction beyond the review): 73 of the 74 PSV10 'SC-' serial-correlation composite rows are dropped because every member flow is also a separate row of the same location (v1 counted those flows twice); SC-017 (single member KG02, not present separately) is kept. The pre-specified F-test grouping is applied to the member flows.",
    "Revision 1 (post hoc, in response to review): S10_update (and S17) use 1,000,000 cluster-label permutations (v1 S10: 10,000); all other permutation counts and all seeds unchanged.",
    "Revision 1 (post hoc, in response to review): S15-S17 add the qualifying non-duplicate Engbers et al. 2024 (MagIC 20507) studies to the post-CNS interval; S18 is the CB04 inferred-longitude check; not pre-specified.",
    "Revision 1: results.json values are unrounded (v1: 3-4 significant figures).",
]
json.dump(out, open(os.path.join(R, "results.json"), "w"), indent=1)
print(json.dumps(out["comparisons"], indent=1))
