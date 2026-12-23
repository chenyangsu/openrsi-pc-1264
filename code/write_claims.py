"""Revision 1: regenerate notes/claims.json from results/results.json (and revision/checks.json).

Each claim keeps the v1 keys (claim, evidence, scope_limits, status) and adds 'values': every number the claim rests on,
as computed, with its JSON path and the v1 value (null if absent in v1). A claim carries "revised_in": "revision-1" if
any of its values changed (v1 results.json was rounded to 3-4 significant figures, so a value is unchanged if the new
value rounds to it), if its status or wording changed, or if it is new. v1 claims: notes/v1_original_claims.json.
"""
import json, os, re

W = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ld = lambda p: json.load(open(os.path.join(W, p)))
R = ld("results/results.json"); V1 = ld("results/v1_original/results.json"); C1 = ld("notes/v1_original_claims.json")
CK = ld("revision/checks.json")


def get(o, path):
    # Keys may contain dots ("45.0", "CNS|45.0", "power0.8"): at each dict level take the longest dot-joined run of
    # path tokens that is a key.
    toks = re.findall(r"[^.\[\]]+|\[\d+\]", path)
    i = 0
    while i < len(toks):
        if toks[i].startswith("["):
            k = int(toks[i][1:-1])
            if not isinstance(o, list) or k >= len(o):
                return None
            o = o[k]
            i += 1
            continue
        if not isinstance(o, dict):
            return None
        j = i
        while j < len(toks) and not toks[j].startswith("["):
            j += 1
        for e in range(j, i, -1):
            key = ".".join(toks[i:e])
            if key in o:
                o = o[key]
                i = e
                break
        else:
            return None
    return o


def sig(x, n):
    return 0.0 if abs(x) < 1e-9 else float(f"{x:.{n}g}")


def same(o, n):
    if isinstance(o, dict) and isinstance(n, dict):
        return set(o) == set(n) and all(same(o[k], n[k]) for k in o)
    if isinstance(o, bool) or isinstance(n, bool) or not isinstance(o, (int, float)) or not isinstance(n, (int, float)):
        if isinstance(o, list) and isinstance(n, list) and len(o) == len(n):
            return all(same(a, b) for a, b in zip(o, n))
        return o == n
    return o == n or o == sig(n, 4) or o == sig(n, 3) or (abs(o) < 1e-9 and abs(n) < 1e-9)


def vals(paths, src="results/results.json", doc=R, v1doc=V1):
    out = {}
    for name, p in paths.items():
        out[name] = dict(value=get(doc, p), v1=get(v1doc, p) if v1doc is not None else None, path=f"{src}:{p}")
    return out


S = R["sensitivities"]; CM = R["comparisons"]
alt = [k for k in S if "dS_ref_deg" in S[k] and "C2" in S[k]["dS_ref_deg"]]
both = [k for k in alt if S[k]["decision"].get("C2", "").startswith("distinct")]
claims = []

claims.append(dict(v1=0, claim=C1[0]["claim"], evidence=C1[0]["evidence"], scope_limits=C1[0]["scope_limits"], status="numerical",
                   values=vals({"N_match_45": "validation.D19_dataset_N_match.45.0",
                                "Sb_max_abs_diff_45_deg": "validation.D19_dataset_Sb_max_abs_diff_deg.45.0",
                                "CNS_45_a_from_published_Sb": "validation.D19_Table2_modelG_from_published_Sb.CNS|45.0.a",
                                "CNS_45_b_from_published_Sb": "validation.D19_Table2_modelG_from_published_Sb.CNS|45.0.b",
                                "PRE_45_a_from_published_Sb": "validation.D19_Table2_modelG_from_published_Sb.PRE|45.0.a",
                                "PRE_45_b_from_published_Sb": "validation.D19_Table2_modelG_from_published_Sb.PRE|45.0.b"})))
claims.append(dict(v1=1, claim=C1[1]["claim"], evidence=C1[1]["evidence"], scope_limits=C1[1]["scope_limits"], status="numerical",
                   values=vals({"Valunistoye_45": "validation.Lhuillier2025_Valunistoye_SB.45.0",
                                "Valunistoye_vd": "validation.Lhuillier2025_Valunistoye_SB.vd",
                                "Valunistoye_none": "validation.Lhuillier2025_Valunistoye_SB.None",
                                "Kupol_45": "validation.Lhuillier2024_Kupol_SB_45deg"})))
claims.append(dict(v1=2, claim=C1[2]["claim"], evidence=C1[2]["evidence"], scope_limits=C1[2]["scope_limits"], status="numerical",
                   values=vals({"note": "validation.D19_NPW17-71_paleolatitude",
                                "CNS_45_recomputed_a": "validation.D19_modelG_recomputed_Sb.CNS|45.0.a",
                                "CNS_45_recomputed_b": "validation.D19_modelG_recomputed_Sb.CNS|45.0.b"})))

fitp = {}
for I in ("CNS", "PRE", "POST", "RECENT"):
    for q in ("n_datasets", "N_after_cutoff", "lambda_range_deg", "n_datasets_N_lt_25", "a_deg", "a_ci95_two_stage", "b",
              "b_ci95_two_stage", "S_at_lambda_ref_deg", "S_at_lambda_ref_ci95_two_stage", "modelG_rms_deg"):
        fitp[f"{I}_{q}"] = f"intervals.{I}.{q}"
claims.append(dict(v1=3, claim="Primary Model G fits (n>=4, k>=50, F-test serial-correlation grouping, N>=10, fixed 45 deg cutoff) for "
                               "CNS, pre-CNS, post-CNS and PSV10 0-10 Ma; revision 1 changes only the PSV10 0-10 Ma fit (PSV10 clusters "
                               "by citation and coordinates, corrected longitudes).",
                   evidence="results/results.json 'intervals'; fig1.",
                   scope_limits=C1[3]["scope_limits"], status="numerical", values=vals(fitp)))

cp = {}
for c in ("C1", "C2", "C3"):
    for q in ("dS_ref_deg", "dS_ref_ci95_two_stage", "p_joint_perm", "p_joint_holm", "p_ref_perm", "p_ref_holm", "p_dir_perm",
              "p_dir_holm", "prespecified_decision"):
        cp[f"{c}_{q}"] = f"comparisons.{c}.{q}"
dec = {c: CM[c]["prespecified_decision"] for c in CM}
any_rej = any(d.startswith("distinct") for d in dec.values())
claims.append(dict(v1=4, claim=("Pre-specified primary test: " + ("no CNS-specific S(lambda) is detected relative to the pre-CNS, 0-10 Ma "
                                "or post-CNS intervals after Holm correction (decision rule: VGP-space and direction-space Holm p < 0.05)."
                                if not any_rej else "the decision rule is met for " +
                                ", ".join(c for c in dec if dec[c].startswith("distinct")) + ".")),
                   evidence="results/results.json 'comparisons' (10,000 cluster-label permutations; Holm over 6 VGP-space and 3 "
                            "direction-space tests); Monte Carlo SEs in 'comparisons_mc_se'.",
                   scope_limits=C1[4]["scope_limits"], status="numerical", values=vals(cp)))

c2p = {"dS_ref_deg": "comparisons.C2.dS_ref_deg", "dS_ref_ci95_two_stage": "comparisons.C2.dS_ref_ci95_two_stage",
       "da_deg": "comparisons.C2.da_deg", "da_ci95_two_stage": "comparisons.C2.da_ci95_two_stage",
       "ds0_deg": "comparisons.C2.ds0_deg", "ds0_ci95_two_stage": "comparisons.C2.ds0_ci95_two_stage",
       "p_joint_holm": "comparisons.C2.p_joint_holm", "p_ref_holm": "comparisons.C2.p_ref_holm", "p_dir_holm": "comparisons.C2.p_dir_holm",
       "loo_dS_ref_range": "sensitivities.S13_leave_one_out.C2.dS_ref_range"}
for k in alt:
    c2p[f"{k}_dS_ref_deg"] = f"sensitivities.{k}.dS_ref_deg.C2"
    c2p[f"{k}_p_holm"] = f"sensitivities.{k}.p_holm.C2"
    c2p[f"{k}_decision"] = f"sensitivities.{k}.decision.C2"
for k in ("S10_update", "S17_update_E24_66_84"):
    if k in S:
        c2p[f"{k}_n_permutations"] = f"sensitivities.{k}.n_permutations"
        c2p[f"{k}_mc_se_C2"] = f"sensitivities.{k}.mc_se.C2"
neg = all(S[k]["dS_ref_deg"]["C2"] < 0 for k in alt)
claims.append(dict(v1=5, claim="CNS VGP and direction dispersion are lower than 0-10 Ma at mid latitude (Delta S(39.4 deg), Delta a, "
                               "Delta s0 < 0 with two-stage 95% CIs excluding 0); Delta S(39.4 deg) is negative in "
                               + ("all" if neg else "not all") + f" {len(alt)} alternative configurations and in all leave-one-out fits; "
                               f"the pre-specified decision rule is met in {len(both)} of {len(alt)} configurations ({', '.join(both) or 'none'}).",
                   evidence="results/results.json comparisons.C2, sensitivities; fig2. S15-S17 are post hoc (revision 1, in response "
                            "to review). S10_update and S17 use 1,000,000 permutations (Monte Carlo SEs in sensitivities.*.mc_se).",
                   scope_limits="Bootstrap CIs are not multiplicity-adjusted; primary pre-specified test not significant after Holm; "
                                "result depends on 15 CNS data sets, 9 with N<25.", status="suggestive", values=vals(c2p)))

c1p = {q: f"comparisons.C1.{q}" for q in ("da_deg", "da_ci95_two_stage", "dS_ref_deg", "dS_ref_ci95_two_stage", "p_joint_perm",
                                         "p_joint_holm", "p_ref_perm", "p_ref_holm")}
for k in alt:
    c1p[f"{k}_p_holm_ref"] = f"sensitivities.{k}.p_holm.C1.ref"
claims.append(dict(v1=6, claim="CNS vs pre-CNS: the curves differ in shape (lower a, larger b in the CNS; Delta a CI excludes 0) but not "
                               "detectably in level at 39.4 deg (Delta S CI includes 0).",
                   evidence="results/results.json comparisons.C1; no sensitivity configuration gives Holm p < 0.05 for Delta S."
                   if all(S[k]["p_holm"]["C1"]["ref"] >= 0.05 for k in alt if "C1" in S[k]["p_holm"]) else
                   "results/results.json comparisons.C1, sensitivities.",
                   scope_limits=C1[6]["scope_limits"], status="suggestive", values=vals(c1p)))

pw = {}
for c in ("C1", "C2"):
    for q in ("min_dS_ref_deg_power0.8_T_ref_alpha0.05", "min_dS_ref_deg_power0.8_T_ref_alpha0.05_over_6", "tau2_deg2",
              "size_at_null_alpha0.05"):
        pw[f"{c}_{q}"] = f"power.{c}.{q}"
pw["C2_power_at_true_dS_3"] = "power.C2.power_table.dS_3"
claims.append(dict(v1=7, claim="Power of the Delta S(39.4 deg) permutation test with the existing data: minimum difference detected with "
                               "80% power at alpha 0.05 and at 0.05/6, for CNS vs 0-10 Ma and CNS vs pre-CNS.",
                   evidence=C1[7]["evidence"], scope_limits=C1[7]["scope_limits"], status="numerical", values=vals(pw)))

nc = {"NC1_type1": "negative_controls.NC1_random_splits_of_PSV10.type1_rate_alpha0.05",
      "NC1_group_sizes": "negative_controls.NC1_random_splits_of_PSV10.group_sizes",
      "NC2_rejection": "negative_controls.NC2_latitude_matched_PSV10_pseudo_CNS.rejection_rate_alpha0.05",
      "NC2_mean_dS_ref_deg": "negative_controls.NC2_latitude_matched_PSV10_pseudo_CNS.mean_dS_ref_deg",
      "NC2_sd_dS_ref_deg": "negative_controls.NC2_latitude_matched_PSV10_pseudo_CNS.sd_dS_ref_deg"}
claims.append(dict(v1=8, claim=C1[8]["claim"], evidence="results/results.json negative_controls.", scope_limits=C1[8]["scope_limits"],
                   status="numerical", values=vals(nc)))
claims.append(dict(v1=9, claim=C1[9]["claim"], evidence=C1[9]["evidence"], scope_limits=C1[9]["scope_limits"], status="suggestive",
                   values=vals({"mean_resid_diff_deg": "exploratory_reversal_frequency.jurassic_155_171.mean_resid_diff_deg",
                                "p_perm": "exploratory_reversal_frequency.jurassic_155_171.p_perm"})))

# ---- new in revision 1 ----
pc = CK["psv10_clusters"]
claims.append(dict(v1=None, claim="Revision 1 (post hoc, in response to review): PSV10 (MagIC 19621) clusters are defined by citation and "
                                  "coordinates; the 21 equatorial Kenya rows (sites 1506-1526, doi:10.1029/2009GC002863) move from location "
                                  "2-Jan (Jan Mayen) to 60-2; longitudes of locations 46 (named in the review) and 19 (not named) are "
                                  "corrected (360 - lon) from the original-study MagIC contributions; site 1777 (CB04) is flagged and "
                                  "excluded (its longitude is wrong in the original file too); 73 of 74 'SC-' composite rows are dropped "
                                  "because their member flows are also separate rows (v1 counted them twice). Afterwards every PSV10 "
                                  "cluster has one citation and no site lies more than 5 deg from its cluster mean; interval counts are "
                                  "unchanged; the 0-10 Ma S(39.4 deg) moves by the amounts in recent_S_attribution.",
                   evidence="revision/checks.json psv10_clusters and unit_tests; code/load_data.py load_psv10; work/tests_unit.json.",
                   scope_limits="The SC rule uses the member flows and the pre-specified F-test grouping instead of PSV10's own SC "
                                "composites. CB04's inferred longitude (255.354) is used only in S18. PSV10-19 (Faial) does not enter "
                                "the primary sample.",
                   status="numerical",
                   values=vals({"n_rows_moved": "psv10_clusters.moves.n_rows", "nearest_site_distance_deg": "psv10_clusters.moves.nearest_site_distance_deg",
                                "n_clusters_v1": "psv10_clusters.n_clusters_v1", "n_clusters_revision_1": "psv10_clusters.n_clusters_revision_1",
                                "n_rows": "psv10_clusters.n_rows", "n_rows_used_revision_1": "psv10_clusters.n_rows_used_revision_1",
                                "multi_citation_v1": "psv10_clusters.clusters_with_more_than_one_citation_v1",
                                "multi_citation_revision_1": "psv10_clusters.clusters_with_more_than_one_citation_revision_1",
                                "max_spread_v1": "psv10_clusters.max_site_distance_from_cluster_mean_deg_v1_top5",
                                "max_spread_revision_1": "psv10_clusters.max_site_distance_from_cluster_mean_deg_revision_1_top5",
                                "sc_n_dropped": "psv10_clusters.sc_composites.n_dropped",
                                "recent_S_attribution": "psv10_clusters.recent_S_attribution.steps",
                                "primary_sample": "psv10_clusters.primary_sample.revision_1"},
                               src="revision/checks.json", doc=CK, v1doc=None)))
ec = CK["engbers_2024"]
ep = {}
for k in ("S15_E24_74_84", "S16_E24_66_84", "S17_update_E24_66_84"):
    if k in S:
        for q in ("n_datasets", "E24_n_added", "a_b", "dS_ref_deg", "dS_ref_ci95_cluster_boot", "p_holm", "decision"):
            ep[f"{k}_{q}"] = f"sensitivities.{k}.{q}"
claims.append(dict(v1=None, claim="Revision 1 (post hoc, in response to review): the Engbers et al. (2024) PSVP database is public (MagIC "
                                  "20507); under the primary criteria no non-duplicate study with median age 74-84 Ma qualifies (S15 = "
                                  "primary data); five studies with median age 66-84 Ma qualify and are added to post-CNS (S16, S17). "
                                  "CNS vs post-CNS (C3) decision under S15-S17: " +
                                  "; ".join(f"{k}: {S[k]['decision'].get('C3')}" for k in ("S15_E24_74_84", "S16_E24_66_84", "S17_update_E24_66_84") if k in S) + ".",
                   evidence="revision/checks.json engbers_2024; results/engbers_selection.csv; results/results.json sensitivities.S15-S17.",
                   scope_limits="The 66-84 Ma window extends 8 Myr beyond the pre-specified post-CNS interval (74-84 Ma); 2 of the 5 "
                                "added studies (Deccan) sit at 66 Ma; Engbers duplicates of D19 and of Lhuillier et al. removed by "
                                "citation and coordinates.",
                   status="numerical", values={**vals({"counts_found": "engbers_2024.counts_found", "n_added_74_84": "engbers_2024.n_added_74_84",
                                                       "n_added_66_84": "engbers_2024.n_added_66_84"}, src="revision/checks.json", doc=CK, v1doc=None),
                                               **vals(ep)}))

out = []
for c in claims:
    i = c.pop("v1")
    d = dict(claim=c["claim"], evidence=c["evidence"], scope_limits=c["scope_limits"], status=c["status"], values=c["values"])
    if i is None:
        d["revised_in"] = "revision-1"; d["new_in_revision_1"] = True
    else:
        o = C1[i]
        changed = [k for k, v in c["values"].items() if not same(v["v1"], v["value"])]
        if changed or o["claim"] != c["claim"] or o["status"] != c["status"] or o["scope_limits"] != c["scope_limits"]:
            d["revised_in"] = "revision-1"
            d["changed_values"] = changed
            d["v1_claim"] = o["claim"]
            if o["status"] != c["status"]:
                d["v1_status"] = o["status"]
    out.append(d)
json.dump(out, open(os.path.join(W, "notes", "claims.json"), "w"), indent=1, ensure_ascii=False)
print(len(out), "claims;", sum("revised_in" in d for d in out), "revised")
