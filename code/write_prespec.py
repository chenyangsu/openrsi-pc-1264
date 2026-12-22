"""Write results/prespec.json (pre-specification) with a UTC timestamp. Refuses to overwrite unless --force."""
import datetime, hashlib, json, os, sys

W = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
out = os.path.join(W, "results", "prespec.json")

spec = {
    "problem": "PC-1264",
    "written_utc": datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
    "status_at_writing": "Only site counts, nominal ages, polarity labels and published VGP columns had been inspected. No dispersion (S, Sb, s, sb) of any real data set had been computed. Published D19 Table 2/3 values and Lhuillier 2024/2025 values were known from reading the papers.",
    "data": {
        "D19": "Doubrovine et al. 2019 (doi:10.1029/2018GC007863) Table S1 site-level compilation, 47 data sets, 74-198 Ma; data set = cluster (DSID); nominal age = D19 Table S2.1 'Age'.",
        "PSV10": "Cromwell et al. 2018 PSV10, MagIC contribution 19621 v5; cluster = MagIC 'location' (one per study); all 0-10 Ma.",
        "update_only": "MagIC 20193 (Lhuillier et al. 2024, Kupol, 84-89 Ma) and MagIC 20245 (Lhuillier et al. 2025, Valunistoye, 66-73 Ma); one cluster each; flows (not author DGs) enter the uniform pipeline. Used only in sensitivity S10.",
        "duplicates": "Within a cluster, rows with identical (lat, lon, dec, inc, k, n) after rounding to 0.01 are dropped (keep first). No cross-source age overlap between D19 (74-198 Ma) and PSV10 (0-10 Ma); MagIC additions post-date D19 literature cut-off (2017); DOIs checked for overlap."
    },
    "site_criteria_primary": {"n_min": 4, "k_min": 50, "dc": "no extra restriction (D19 DC>=3 as compiled; PSV10 DC>=4 as compiled)",
                              "rationale": "PSV10 published criteria (n>=4, kw>=50) applied to every interval."},
    "vgp": "Computed from site dec/inc and site lat/lon for all sources (Butler 1992 formula); aligned to the data set principal axis (reverse polarity flipped).",
    "serial_correlation_primary": "After site criteria, within each cluster and in source-table order, consecutive site means are merged greedily when the equal-kappa F test (Watson 1956; McFadden & Lowes 1981; sample resultant R_i = n_i - (n_i-1)/k_i) does not reject a common mean at alpha=0.05; merged entry: vector sum of sample resultants, n = sum n, k = (n-1)/(n-R), location = mean site location. Applied on top of any grouping already in the compiled tables.",
    "cluster_inclusion": "N >= 10 site-level entries after site criteria and SC grouping (before transitional cutoff).",
    "transitional_cutoff_primary": "Fixed 45 deg, iterative (remove farthest VGP from the recomputed Fisher mean one at a time). Sensitivities: Vandamme (1994) A = 1.8 S + 5 (S uncorrected, iterative); no cutoff.",
    "dispersion": {
        "vgp_space": "S^2 = sum(Delta_i^2)/(N-1) about the Fisher mean pole; Sb^2 = S^2 - (1/N) sum(Sw_i^2/n_i); Sw_i = 81/sqrt(K_i), K_i = k_i / [(5 + 18 sin^2 l + 9 sin^4 l)/8], l = 90 - angle(site, mean pole) (D19 eqs. 1, 3-5). Sb = 0 if Sb^2 < 0 (flagged).",
        "paleolatitude_vgp": "90 - angle(mean site location, mean pole) (D19).",
        "direction_space": "s^2 = sum(delta_i^2)/(N-1) about the Fisher mean direction of the sites retained by the VGP cutoff; sb^2 = s^2 - (1/N) sum(81^2/k_i/n_i); paleolatitude from mean inclination, tan I = 2 tan l."
    },
    "intervals_primary": {
        "CNS": "D19 nominal age 84 <= age <= 126 Ma (D19 assignment, GTS2012 boundaries)",
        "PRE": "126 < age <= 198 Ma (D19 pre-CNS, Jurassic-Early Cretaceous reversing field)",
        "POST": "74 <= age < 84 Ma (D19 post-CNS)",
        "RECENT": "PSV10, 0-10 Ma"
    },
    "models": {
        "ModelG": "S_b(l) = sqrt(a^2 + (b l)^2), l = |paleolatitude| in deg; unweighted least squares, a >= 0, b >= 0 (D19 method). Point estimates by scipy least_squares; permutation/power refits on a grid a 0-30 step 0.1, b 0-0.6 step 0.002.",
        "ModelA": "s_b(l) = s0 (1 + 3 sin^2 l)^(-1/2), least squares (descriptive).",
        "DirLinear": "s_b = c0 + c1 |l| (two-parameter direction-space model for tests)."
    },
    "reference_latitude": "l_ref = median |paleolatitude (VGP-space definition)| of the CNS clusters passing the primary criteria (dispersion-independent).",
    "primary_comparisons": ["C1: CNS vs PRE", "C2: CNS vs RECENT", "C3: CNS vs POST"],
    "primary_tests_vgp_family": {
        "T_joint": "Chow-type F for a common Model G: F = [(RSS_pool - RSS_A - RSS_B)/2] / [(RSS_A + RSS_B)/(n_A + n_B - 4)]; p-value from 10,000 random permutations of cluster labels between the two intervals, p = (1 + #{F* >= F}) / (1 + 10,000).",
        "T_ref": "Delta S(l_ref) = S_CNS(l_ref) - S_X(l_ref) from Model G fits; two-sided permutation p (|Delta*| >= |Delta|), 10,000 permutations of cluster labels.",
        "multiplicity": "Holm over the 6 tests (3 comparisons x 2 statistics), family-wise alpha = 0.05."
    },
    "primary_tests_direction_family": {
        "T_dir": "Chow-type F for a common DirLinear model (2 parameters), 10,000 cluster-label permutations.",
        "multiplicity": "Holm over the 3 comparisons, alpha = 0.05."
    },
    "decision_rule": "A CNS-specific S(l) relative to interval X is declared only if (i) T_joint or T_ref for X has Holm-adjusted p < 0.05 AND (ii) T_dir for X has Holm-adjusted p < 0.05. A VGP-space rejection without (ii) is reported as 'not confirmed in direction space'. No rejection: report as no detectable difference with the minimal detectable effect from the power analysis; never as evidence of equality.",
    "uncertainty": "Two-stage cluster bootstrap, B = 2000: resample clusters with replacement within each interval; within each drawn cluster resample its site-level entries (after SC grouping) with replacement, re-apply cutoff, recompute Sb, sb and paleolatitudes; refit. Percentile 95% intervals for a, b, S(l_ref), s0, c1 and for between-interval differences (independent resampling per interval). Also report the one-stage (cluster-only, D19-style) bootstrap.",
    "negative_controls": {
        "NC1_random_split": "500 random splits of RECENT clusters into two groups of sizes (n_CNS, n_RECENT - n_CNS); each split tested with T_joint, T_ref, T_dir using 999 permutations; report rejection rate at alpha = 0.05 (expected 0.05).",
        "NC2_latitude_matched": "200 draws of a pseudo-CNS from RECENT clusters matched to the CNS paleolatitudes (nearest unused |l| for each CNS cluster, random tie order with jitter), tested against the remaining RECENT clusters (999 permutations); rejection rate (tests whether unequal latitude coverage alone produces rejections).",
        "relabelling": "The permutation null itself is the cluster-level random relabelling control (site-level relabelling would break within-cluster dependence and is not used)."
    },
    "power": "Parametric simulation at the observed |l| of the two intervals: S_i = G(l_i; a0, b0) + effect + e_i, e_i ~ N(0, sigma_i^2 + tau^2); sigma_i = per-cluster site-bootstrap SE (500 reps), tau^2 = method-of-moments excess variance of pooled-fit residuals; (a0, b0) = pooled fit. Effects: shift of S(l_ref) by 1-6 deg via a (b fixed) and change of b by 0.05-0.15 (a fixed); 300 simulations x 999 permutations each, alpha 0.05 and 0.05/6; report minimal effect with power >= 0.8.",
    "sensitivities": {
        "S1": "Vandamme cutoff", "S2": "no cutoff", "S3": "no extra SC grouping",
        "S4": "n >= 5, k >= 50", "S5": "D19 original criteria (n >= 3, no k cut, N >= 9, no extra SC)",
        "S6": "N >= 25", "S7": "GTS2020 windows: CNS 84-121.4 Ma, PRE 121.4-198", "S8": "exclude clusters whose D19 age range crosses 84 or 126 Ma",
        "S9": "D19 sites with DC >= 4 only", "S10": "update: + Kupol to CNS, + Valunistoye to POST (window 66-84 Ma)",
        "S11": "PSV10 studies merged into localities (same MagIC location_alternatives and within 5 deg of each other)",
        "S12": "weighted LS (w = 1/(sigma_i^2 + tau^2))", "S13": "leave-one-cluster-out influence on T_ref and Delta S(l_ref) for each comparison",
        "S14": "only clusters inside the common |l| range of the two intervals"
    },
    "reversal_frequency": "Exploratory only, no inferential claim: tabulate S(l_ref), a, b per interval against average reversal rates quoted from D19 (CNS ~0.05, PRE ~4.6, 0-10 Ma 4.4-4.8 per Myr). Exploratory permutation test within PRE: residuals (from the PRE Model G) of clusters with nominal age 155-171 Ma (Jurassic hyperactivity, D19 text) vs other PRE clusters (unadjusted).",
    "validation": "Reproduce D19 Table S2.1-S2.3 data-set Sb, sb and Table 2/3 Model G and Model A fits using D19 criteria and D19 intervals; reproduce Lhuillier et al. 2025 Table 2 'Groups, all' SB (none/Vandamme/45 deg) and Lhuillier et al. 2024 Kupol SB using the authors' DGs.",
    "software": "numpy/scipy (code/pmag.py); seeds fixed in each script."
}

if os.path.exists(out) and "--force" not in sys.argv:
    sys.exit("prespec exists; use --force")
os.makedirs(os.path.dirname(out), exist_ok=True)
with open(out, "w") as f:
    json.dump(spec, f, indent=1)
print(spec["written_utc"], hashlib.sha256(open(out, "rb").read()).hexdigest())
