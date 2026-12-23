"""Figures (PNG 600 dpi + PDF) from results/*.json and results/clusters_primary.csv."""
import json, os, sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pmag
from load_data import W

R = os.path.join(W, "results"); F = os.path.join(R, "figures")
os.makedirs(F, exist_ok=True)
plt.rcParams.update({"font.family": "Arial", "font.size": 7, "axes.labelsize": 7, "axes.titlesize": 7.5,
                     "xtick.labelsize": 6.5, "ytick.labelsize": 6.5, "legend.fontsize": 6.2, "pdf.fonttype": 42,
                     "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6})
MM = 1 / 25.4
# Okabe-Ito
COL = {"CNS": "#D55E00", "PRE": "#0072B2", "POST": "#009E73", "RECENT": "#7F7F7F"}
MK = {"CNS": "o", "PRE": "s", "POST": "^", "RECENT": "D"}
LS = {"CNS": "-", "PRE": "--", "POST": ":", "RECENT": "-."}
LAB = {"CNS": "CNS (84-126 Ma)", "PRE": "pre-CNS (>126-198 Ma)", "POST": "post-CNS (74-<84 Ma)", "RECENT": "PSV10 (0-10 Ma)"}


def save(fig, name):
    fig.savefig(os.path.join(F, name + ".png"), dpi=600, bbox_inches="tight", pad_inches=0.03)
    fig.savefig(os.path.join(F, name + ".pdf"), bbox_inches="tight", pad_inches=0.03)
    plt.close(fig)


def fig1():
    main = json.load(open(os.path.join(R, "raw_main.json")))
    ct = pd.read_csv(os.path.join(R, "clusters_primary.csv"), index_col=0)
    zb = np.load(os.path.join(W, "work", "intervalboot_primary.npz"))
    fits = main["fits"]; lam_ref = main["lam_ref"]
    fig, axs = plt.subplots(1, 2, figsize=(180 * MM, 75 * MM), constrained_layout=True)
    L = np.linspace(0, 90, 181)
    for iv in ["RECENT", "PRE", "POST", "CNS"]:
        sub = ct[ct.interval == iv]
        n = len(sub)
        for k, ax in enumerate(axs):
            x = sub.lam if k == 0 else sub.lam_inc
            y = sub.Sb if k == 0 else sub.sb
            lo = sub.Sb_lo if k == 0 else sub.sb_lo; hi = sub.Sb_hi if k == 0 else sub.sb_hi
            small = iv == "RECENT"
            ax.errorbar(x, y, yerr=[np.clip(y - lo, 0, None), np.clip(hi - y, 0, None)], fmt=MK[iv], ms=2.2 if small else 3.4,
                        mfc="white" if small else COL[iv], mec=COL[iv], ecolor=COL[iv], elinewidth=0.4 if small else 0.6,
                        capsize=0, alpha=0.75 if small else 1.0, zorder=2 if small else 3, mew=0.6,
                        label=f"{LAB[iv]}, n = {n}")
            bt = zb[f"two_stage_{iv}"]
            if k == 0:
                f = fits[iv]
                curves = np.sqrt(bt[:, 0][:, None] ** 2 + (bt[:, 1][:, None] * L[None, :]) ** 2)
                ax.plot(L, pmag.modelG(L, f["a"], f["b"]), LS[iv], color=COL[iv], lw=1.1 if iv != "POST" else 0.8, zorder=4)
            else:
                f = fits[iv]
                curves = bt[:, 3][:, None] / np.sqrt(1 + 3 * np.sin(np.radians(L))[None, :] ** 2)
                ax.plot(L, pmag.modelA(L, f["s0"]), LS[iv], color=COL[iv], lw=1.1 if iv != "POST" else 0.8, zorder=4)
            if iv in ("CNS", "PRE", "RECENT"):
                ax.fill_between(L, np.percentile(curves, 2.5, 0), np.percentile(curves, 97.5, 0), color=COL[iv],
                                alpha=0.13, lw=0, zorder=1)
    # revision 1 (in response to review): axis limits from the data so that no point or error bar is clipped
    # (v1 used a fixed 0-36 deg y range, which cut two panel B points/error bars); same limits in both panels.
    y_hi = float(np.nanmax(np.r_[ct.Sb_hi.values, ct.sb_hi.values, ct.Sb.values, ct.sb.values]))
    x_hi = float(np.nanmax(np.r_[ct.lam.values, ct.lam_inc.values]))
    top = max(36.0, 4.0 * np.ceil((y_hi + 0.5) / 4.0)); right = max(80.0, 10.0 * np.ceil((x_hi + 1.0) / 10.0))
    assert float(np.nanmin(np.r_[ct.Sb_lo.values, ct.sb_lo.values])) >= 0.0 and y_hi < top and x_hi < right
    for k, ax in enumerate(axs):
        ax.set_xlim(0, right); ax.set_ylim(0, top)
        ax.axvline(lam_ref, color="k", lw=0.5, ls=(0, (2, 2)), zorder=0)
        ax.text(lam_ref + 0.8, top - 0.5, f"$\\lambda_{{ref}}$ = {lam_ref:.1f}°", fontsize=6, va="top")
        ax.spines[["top", "right"]].set_visible(False)
    axs[0].set_xlabel("Absolute paleolatitude |λ| from mean VGP (°)")
    axs[0].set_ylabel("VGP dispersion corrected for within-site scatter, $S_b$ (°)")
    axs[1].set_xlabel("Absolute paleolatitude |λ| from mean inclination (°)")
    axs[1].set_ylabel("Direction dispersion corrected for within-site scatter, $s_b$ (°)")
    axs[0].set_title("A  VGP space: Model G, $S_b = \\sqrt{a^2 + (b\\lambda)^2}$", loc="left")
    axs[1].set_title("B  Direction space: Model A, $s_b = s_0 (1 + 3\\sin^2\\lambda)^{-1/2}$", loc="left")
    h, l = axs[0].get_legend_handles_labels()
    fig.legend(h[::-1], l[::-1], loc="outside upper center", ncol=4, frameon=False, handletextpad=0.3)
    fig.text(0.5, -0.01, "Each point is one data set (cluster) after n ≥ 4, k ≥ 50, serial-correlation grouping, N ≥ 10 and a 45° VGP cutoff. "
             "Error bars: 95% site-level bootstrap percentile intervals (2000 resamples). Lines: least-squares fits; "
             "shaded bands: pointwise 95% two-stage bootstrap intervals (clusters, then sites; 2000 resamples).",
             ha="center", va="top", fontsize=5.8, wrap=True)
    save(fig, "fig1_dispersion_vs_latitude")


def fig2():
    main = json.load(open(os.path.join(R, "raw_main.json")))
    sb = json.load(open(os.path.join(R, "raw_sens_boot.json")))
    sens = json.load(open(os.path.join(R, "raw_sens.json")))
    labels = {"primary": "Primary (45° cutoff, n ≥ 4, k ≥ 50, SC grouping, N ≥ 10)", "S1_vandamme": "S1 Vandamme cutoff",
              "S2_no_cutoff": "S2 no cutoff", "S3_no_sc": "S3 no serial-correlation grouping", "S4_n5k50": "S4 n ≥ 5, k ≥ 50",
              "S5_D19_criteria": "S5 D19 criteria (n ≥ 3, no k, N ≥ 9)", "S6_N25": "S6 N ≥ 25",
              "S7_GTS2020": "S7 GTS2020 windows (CNS 84-121.4 Ma)", "S8_no_straddle": "S8 no age range across a boundary",
              "S9_DC4": "S9 D19 sites with DC ≥ 4", "S10_update": "S10 + Kupol (CNS), + Valunistoye (post)",
              "S11_psv10_localities": "S11 PSV10 studies merged into localities"}
    order = list(labels)
    comps = [("C1", "CNS minus pre-CNS"), ("C2", "CNS minus PSV10 (0-10 Ma)")]
    fig, axs = plt.subplots(1, 2, figsize=(180 * MM, 82 * MM), sharey=True, constrained_layout=True)
    for ax, (c, title) in zip(axs, comps):
        y = 0
        yt, yl = [], []
        for tag in order:
            r = sb.get(tag, {}).get(c)
            if r is None:
                y -= 1; continue
            t = main["tests"][c] if tag == "primary" else sens[tag]["tests"].get(c)
            if tag == "primary":
                lo, hi = main["fits"]["diff"][c]["dS_ref_ci95_two_stage"]
                ax.plot([lo, hi], [y + 0.18] * 2, color="k", lw=1.0)
                ax.plot(main["fits"]["diff"][c]["dS_ref"], y + 0.18, "o", color="k", ms=3.2)
            lo, hi = r["ci95_cluster_boot"]
            sig = t is not None and t["p_ref_holm"] < 0.05
            ax.plot([lo, hi], [y] * 2, color=COL["CNS"] if sig else "#555555", lw=0.8)
            ax.plot(r["dS_ref"], y, "s", ms=3.0, mfc=COL["CNS"] if sig else "white", mec=COL["CNS"] if sig else "#555555", mew=0.7)
            pr = t["p_ref"] if t else np.nan
            ax.text(7.6, y, f"{r['nA']}/{r['nB']}   p = {pr:.3f}", fontsize=5.6, va="center", ha="right")
            yt.append(y); yl.append(labels[tag]); y -= 1
        for key, lab in [("S13_loo", None)]:
            lr = sens["S13_loo"][c]["dS_ref_range"]
            ax.plot(lr, [y] * 2, color="#555555", lw=2.2, solid_capstyle="butt", alpha=0.6)
            yt.append(y); yl.append("S13 leave-one-cluster-out (range of estimates)")
            ax.text(7.6, y, f"p_ref {sens['S13_loo'][c]['p_ref_range'][0]:.3f}-{sens['S13_loo'][c]['p_ref_range'][1]:.3f}",
                    fontsize=5.6, va="center", ha="right"); y -= 1
        t14 = sens["S14_common_lat"]["tests"].get(c)
        if t14:
            ax.plot(t14["dS_ref"], y, "s", ms=3.0, mfc="white", mec="#555555", mew=0.7)
            ax.text(7.6, y, f"{t14['lam_range'][0]:.0f}-{t14['lam_range'][1]:.0f}°: {t14['nA']}/{t14['nB']}   p = {t14['p_ref']:.3f}",
                    fontsize=5.6, va="center", ha="right")
            yt.append(y); yl.append("S14 only data sets in the common |λ| range"); y -= 1
        t12 = sens["S12_weighted"]["tests"][c]
        ax.plot(t12["weighted_fit"]["dS_ref"], y, "s", ms=3.0, mfc="white", mec="#555555", mew=0.7)
        ax.text(7.6, y, f"{t12['nA']}/{t12['nB']}   p = {t12['p_ref']:.3f}", fontsize=5.6, va="center", ha="right")
        yt.append(y); yl.append("S12 weighted least squares"); y -= 1
        ax.axvline(0, color="k", lw=0.6)
        ax.set_xlim(-10, 8)
        ax.set_yticks(yt); ax.set_yticklabels(yl)
        ax.set_xlabel(f"Δ$S_b$(λ = {main['lam_ref']:.1f}°), {title} (°)")
        ax.set_title(title, loc="left")
        ax.spines[["top", "right"]].set_visible(False)
        ax.text(7.6, 0.85, "n CNS/other   p (perm.)", fontsize=5.6, ha="right", va="bottom", style="italic")
    fig.text(0.5, -0.01, "Squares: Model G estimate of the difference at the reference latitude; lines: 95% cluster-level bootstrap "
             "percentile intervals (2000 resamples); black circle and line: primary estimate with 95% two-stage bootstrap interval. "
             "p: unadjusted two-sided permutation p for ΔS(λref) (10,000 relabellings of clusters; 2000 for leave-one-out). "
             "Filled orange symbols: Holm-adjusted p < 0.05 for ΔS(λref) (Holm over the 6 VGP-space tests of that configuration); the primary analysis did not reach it.",
             ha="center", va="top", fontsize=5.6, wrap=True)
    save(fig, "fig2_sensitivity_forest")


def fig3():
    pw = json.load(open(os.path.join(R, "raw_power.json")))
    fig, axs = plt.subplots(1, 2, figsize=(180 * MM, 66 * MM), constrained_layout=True)
    names = {"C1": "CNS vs pre-CNS", "C2": "CNS vs PSV10", "C3": "CNS vs post-CNS"}
    cc = {"C1": COL["PRE"], "C2": COL["RECENT"], "C3": COL["POST"]}
    mk = {"C1": "o", "C2": "s", "C3": "^"}
    for c, r in pw.items():
        sc = r["scenarios"]
        ks = ["null_0.0"] + [f"dS_{d}" for d in (1, 2, 3, 4, 5, 6)]
        x = [abs(sc[k]["true_dS_ref"]) for k in ks]
        for key, ls, lab in [("power_ref_a05", "-", "α = 0.05"), ("power_ref_a05_6", "--", "α = 0.05/6")]:
            axs[0].plot(x, [sc[k][key] for k in ks], ls, marker=mk[c], ms=2.8, color=cc[c], lw=0.9,
                        label=f"{names[c]} (n = {r['nA']}/{r['nB']}), {lab}")
        kb = ["null_0.0", "db_0.05", "db_0.1", "db_0.15"]
        for key, ls in [("power_joint_a05", "-"), ("power_joint_a05_6", "--")]:
            axs[1].plot([0, 0.05, 0.10, 0.15], [sc[k][key] for k in kb], ls, marker=mk[c], ms=2.8, color=cc[c], lw=0.9)
    for ax in axs:
        ax.axhline(0.8, color="k", lw=0.5, ls=":"); ax.axhline(0.05, color="k", lw=0.4, ls=(0, (1, 2)))
        ax.set_ylim(0, 1.02); ax.set_ylabel("Power (fraction of 300 simulations rejecting)")
        ax.spines[["top", "right"]].set_visible(False)
    axs[0].set_xlabel("True reduction of CNS $S_b$ at λref = 39.4° (°) (a lowered, b fixed)")
    axs[1].set_xlabel("True increase of CNS Model G slope b (a fixed)")
    axs[0].set_title("A  Permutation test of ΔS(λref)", loc="left"); axs[1].set_title("B  Permutation test of joint (a, b) difference", loc="left")
    h, l = axs[0].get_legend_handles_labels()
    fig.legend(h, l, loc="outside upper center", ncol=3, frameon=False, fontsize=5.8)
    fig.text(0.5, -0.01, "Simulated $S_b$ at the observed data-set latitudes from the pooled Model G fit of each pair plus N(0, σ_i² + τ²) noise "
             "(σ_i: site-bootstrap SE of each data set; τ²: excess between-data-set variance); each simulation tested with 999 "
             "cluster-label permutations. α = 0.05/6 is the strictest Holm step. Dotted lines: power 0.8 and 0.05. "
             "With 3 post-CNS data sets the joint test exceeds its nominal size (0.18 at no effect).", ha="center", va="top", fontsize=5.6, wrap=True)
    save(fig, "fig3_power")


def fig4():
    V = pd.read_csv(os.path.join(W, "work", "validation_D19_datasets.csv"), keep_default_na=False)
    fig, ax = plt.subplots(figsize=(88 * MM, 80 * MM), constrained_layout=True)
    mk = {"vd": ("o", "Vandamme cutoff"), "45.0": ("s", "45° cutoff"), "None": ("^", "no cutoff")}
    cols = ["#0072B2", "#D55E00", "#009E73"]
    for (m, (mm, lab)), c in zip(mk.items(), cols):
        g = V[V["mode"] == m]
        ax.plot(g.Sb_pub, g.Sb, mm, ms=3, mfc="none", mec=c, mew=0.7,
                label=f"{lab}: n = {len(g)}, max |diff| = {np.abs(g.Sb - g.Sb_pub).max():.2f}°")
    ax.plot([0, 30], [0, 30], color="k", lw=0.5)
    ax.set_xlabel("$S_b$ published in Doubrovine et al. (2019) Tables S2.1-S2.3 (°)")
    ax.set_ylabel("$S_b$ recomputed here from Table S1 sites (°)")
    ax.set_xlim(0, 30); ax.set_ylim(0, 30)
    ax.legend(frameon=False, loc="upper left")
    ax.spines[["top", "right"]].set_visible(False)
    ax.set_title("Validation: 47 data sets × 3 cutoffs reproduced (D19 criteria)", loc="left")
    save(fig, "fig4_validation_D19")


if __name__ == "__main__":
    for f in sys.argv[1:] or ["fig1", "fig2", "fig3", "fig4"]:
        globals()[f]()
