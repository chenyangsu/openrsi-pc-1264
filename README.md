# PC-1264 | Paleosecular variation across the Cretaceous Normal Superchron

**The pre-specified tests rerun on corrected data found no detectable difference between the Cretaceous Normal Superchron (CNS) and any comparison interval.** At 39.4° absolute paleolatitude, the 15 CNS data sets gave a fitted dispersion of 13.9° (95% CI 11.65° to 15.27°). The CNS estimate was lower than the 0–10 Ma estimate in the primary analysis (16.85°, 95% CI 15.31° to 17.55°) and all 15 alternative configurations. This difference is suggestive. Neither primary virtual geomagnetic pole (VGP) test passed the Holm threshold for this comparison (joint p = 0.0636, ΔS p = 0.0700).

## Revision 1

**All corrections, reruns and added analyses in Revision 1 were post hoc, in response to review.** The pre-specified tests and decision rule stayed the same. The reviewers asked us to correct PSV10 clusters and longitudes, rerun all dependent analyses, fix clipping in Fig. 1B and check the public Engbers et al. (2024) archive.

- **PSV10.** We reassigned 21 Kenya rows, corrected longitude signs in Mexico and Faial, and excluded site 1777. We also found 73 composite rows that double-counted flows. The input fell from 2475 to 2401 rows. The same 63 PSV10 clusters qualified, with 1509 retained units versus 1560 in v1. Removing the composites caused the largest shift in S(39.4°), which rose from 16.75° (95% CI 15.2° to 17.43°) in v1 to 16.85° (95% CI 15.31° to 17.55°). The [stepwise estimates](revision/checks.json) are under `psv10_clusters.recent_S_attribution`.
- **Tests.** The CNS minus PSV10 contrast changed from -2.856° (95% CI -4.947° to -0.7239°) in v1 to -2.950° (95% CI -5.081° to -0.818°). The adjusted VGP p values fell from 0.0858 for both tests to 0.0636 for the joint test and 0.0700 for ΔS. The direction p value fell from 0.0372 to 0.0219. We reran the fits, bootstrap intervals, permutation tests, controls, power simulations and sensitivities. We also checked that Fig. 1 shows every point and error bar.
- **Engbers et al.** Our statement that the data were unavailable was wrong. [MagIC 20507](https://doi.org/10.7288/v4/magic/20507) yielded no additional qualifying study in the primary post-CNS window and 5 in the wider window. Fig. 2 omits S15–S18. Their results are in [`results/results.json`](results/results.json) under `sensitivities`. The general caption in Fig. 2 gives 10,000 permutations. S10 used 1,000,000.
- **Reproducibility.** V1 is preserved in [`results/v1_original/`](results/v1_original/) and [`notes/v1_original_claims.json`](notes/v1_original_claims.json). A full rerun in a fresh copy with new downloads gave 0 differences across 43 files after excluding runtime and PDF dates ([comparison](revision/reproducibility.json)). The script now fixes the PDF date. That change came after the comparison. An independent check confirmed the Engbers counts, duplicates and selection.

## Primary comparisons

ΔS is the CNS estimate minus the comparison estimate at 39.4°, the median absolute paleolatitude of the CNS data sets. The table reports two-stage bootstrap 95% intervals and Holm-adjusted permutation results. The rule required p < 0.05 for at least one VGP test and for the direction test in the same comparison. The intervals have no multiplicity adjustment. [`results/results.json`](results/results.json) gives the estimates and p values under `comparisons` and Monte Carlo standard errors under `comparisons_mc_se`.

| Comparison interval | ΔS in degrees (95% CI) | Joint VGP p | ΔS p | Direction p |
|---|---:|---:|---:|---:|
| C1, pre-CNS | -1.788 (-4.865 to 1.144) | 0.104 | 0.6 | 0.0248 |
| C2, PSV10 (0–10 Ma) | -2.950 (-5.081 to -0.818) | 0.0636 | 0.0700 | 0.0219 |
| C3, post-CNS | -2.656 (-6.854 to 3.19) | 0.6 | 0.6 | 0.147 |

**CNS versus 0–10 Ma.** ΔS stayed negative in all 78 leave-one-out fits. The descriptive Model A fit also gave lower equatorial direction dispersion for the CNS. Lhuillier et al. (2024) reported lower dispersion at high latitudes late in the CNS. Here the comparison uses a midlatitude estimate from a curve fitted across data sets.

C2 met the decision rule in 3 of 15 alternative configurations. V1 reported 2 of 13 sensitivity analyses. The revised count covers S1–S11 and S15–S18. It excludes the separate weighting, leave-one-out and common-latitude checks.

| Sensitivity | Change and result for C2 |
|---|---|
| S6, `S6_N25` | Requiring N ≥ 25 left 6 CNS clusters and 22 PSV10 clusters, down from 24 PSV10 clusters. The rule was not met (ΔS = -1.683°, Holm-adjusted joint p = 0.614). |
| S10, `S10_update` | Adding Kupol to the CNS and Valunistoye to post-CNS met the rule (ΔS = -3.139°, Holm-adjusted direction p = 0.0169). With 1,000,000 permutations, both adjusted VGP p values fell to 0.0398 from 0.049 for the joint test and 0.0456 for ΔS in v1. Both remained below 0.05 by more than their Monte Carlo standard errors (0.0005 each). |
| S11, `S11_psv10_localities` | Merging nearby studies into 41 localities, down from 42, still met the rule (ΔS = -3.418°, Holm-adjusted joint p = 0.0072, ΔS p = 0.0120). |
| S17 | Adding the Engbers studies to S10 changed only the post-CNS sample. C2 therefore repeats the S10 result. |
| S18 | Including CB04 at its inferred longitude gave ΔS = -2.936°. The rule was not met. |

**CNS versus the preceding interval.** The unadjusted C1 tests were unchanged. Only the adjusted direction p value moved, from 0.0372 to 0.0248, because C2 belongs to the same Holm family. The fitted CNS curve starts lower and rises more steeply. The shape difference is suggestive. The pre-CNS data span only 16.6° to 54.0°, and b reaches its lower bound. The resulting estimates of Δa and Δb are strongly correlated. No sensitivity analysis gave a Holm-adjusted p < 0.05 for ΔS. The primary decision agrees with the qualitative conclusion of Doubrovine et al. (2019), who compared overlapping confidence regions.

**CNS versus the following interval.** Only 3 post-CNS data sets qualified. The comparison is uninformative. Under the simulated null, the joint test rejected at a rate of 0.183, above the nominal size of 0.05. Power for ΔS stayed below 0.4 even at the largest simulated contrast of 3.83°.

**Engbers et al. (2024) screen (post hoc, in response to review).** The PSVP archive contains 1,667 sites spanning 23.3–82.0 Ma, including 110 in 74–84 Ma and 378 in 66–84 Ma. We grouped sites by location and citation, then assigned studies by median site age. We corrected longitude signs for Montana and Cordillera and checked citations and coordinates for duplicates. The [selection table](results/engbers_selection.csv) records each exclusion.

- **S15.** From 74 Ma up to but excluding 84 Ma, Montana, Lhasa, Gongju and Minusa duplicate Doubrovine et al. (2019) data sets NPW17-41, NPW17-63, NPW17-39 and NPW17-43, respectively. Chukotka contains the Valunistoye VP3 and VP4 flows in MagIC 20245. South Eastern Desert had 8 grouped units, below the required 10. S15 therefore has the primary sample, fitted estimates and decisions. Its permutation p values differ slightly from the primary values because the tests used different relabellings.
- **S16 and S17.** Extending the window to 66 Ma added 5 studies. Both Deccan studies have a median age of 66 Ma. The others are Autlan, Shiquanhe and Cordillera. Patagonia duplicates NPW17-44. S16 had 8 post-CNS data sets. S17 combined the additions with S10 and had 9. For C3, ΔS was -2.959° in S16 (both adjusted VGP p values = 0.0990) and -3.373° in S17, and neither met the rule. With 1,000,000 permutations in S17, both adjusted VGP p values were 0.0506. The gap above 0.05 was comparable to the Monte Carlo standard error of 0.0004.

## Estimating the latitude curve

Model G describes the angular dispersion of VGPs after correction for within-site scatter. For absolute paleolatitude λ in degrees, **S(λ) = √(a² + (bλ)²)**. Here a is equatorial dispersion in degrees and b is dimensionless. Parentheses give two-stage bootstrap 95% confidence intervals.

| Interval | Data sets | Retained units | a (°) | b | S(39.4°) (°) |
|---|---:|---:|---:|---:|---:|
| CNS | 15 | 322 | 8.808 (5.032 to 11.48) | 0.2728 (0.1699 to 0.3311) | 13.9 (11.65 to 15.27) |
| Pre-CNS | 12 | 522 | 15.68 (10.97 to 16.64) | 0.0 (0.0 to 0.3115) | 15.68 (12.87 to 17.67) |
| Post-CNS | 3 | 46 | 16.43 (0.0 to 19.53) | 0.05113 (0.0 to 0.3654) | 16.55 (10.79 to 19.89) |

For the 0–10 Ma comparison, 1990 PSV10 sites passed the site criteria. Grouping left 1572 units and the cutoff retained 1509 across 63 data sets. The fitted equatorial dispersion was higher than in the CNS. The corrected PSV10 estimates and intervals are under `intervals.RECENT` in [`results/results.json`](results/results.json).

**[Fig. 1. Dispersion by absolute paleolatitude](results/figures/fig1_dispersion_vs_latitude.png).** Each point represents one data set after selection. Panel A shows corrected VGP dispersion and Model G against paleolatitude from the mean pole. Panel B shows corrected direction dispersion and the descriptive Model A fit against paleolatitude from mean inclination. Error bars give site-bootstrap 95% percentile intervals. Shading gives pointwise two-stage bootstrap 95% intervals for the CNS, pre-CNS and PSV10 curves. Both use 2000 resamples. The vertical line marks 39.4°. Both panels use data-dependent limits reaching 44° on the vertical axis. The plotting code checks that all points and error bars fit.

**PSV10 corrections.** The original MagIC location label put equatorial Kenya sites 1506–1526 in PSV10-2-Jan with Jan Mayen. Only this cluster mixed citations. The nearest sites with the Kenya citation were in PSV10-60-2. Moving the 21 rows there left 23 Jan Mayen rows. Each of the 83 input clusters now has one citation.

For PSV10-46 (Mexico) and PSV10-19 (Faial, Azores), replacing longitude with 360° minus the recorded longitude reproduced the original coordinates in MagIC 19145 and 16342. Faial did not enter the primary sample. The swapped positions, ages and counts for locations 31 and 42 do not affect the analysis, which uses site-level values.

PSV10-35 site 1777 (CB04) also has longitude 219.354° E in MagIC 18675. Reversing the sign worsens agreement with its published pole. We flagged and excluded it. Only S18 uses the inferred 255.354° E.

We dropped 73 of 74 `SC-` composites because every member flow also appeared separately at the same location. We kept SC-017 because its member KG02 had no separate row. We then applied the pre-specified grouping rule to the member flows.

**Selection.** The primary analysis uses nominal ages from Doubrovine et al. (2019). The CNS spans 84–126 Ma, pre-CNS covers ages above 126 through 198 Ma, and post-CNS covers 74 Ma up to but excluding 84 Ma. Each Table S1 data set and each corrected PSV10 study cluster entered separately. The same steps applied to every interval.

- Remove duplicate rows within clusters. Require at least 4 samples per site and Fisher precision k ≥ 50.
- To limit serial correlation, merge consecutive site means when an equal-precision F test fails to reject a common mean at α = 0.05. Keep clusters with at least 10 units after grouping. This step assumes that row order in the source tables follows stratigraphy.
- Recompute VGPs from site coordinates and directions. Align polarities to the cluster’s principal axis. Remove the farthest pole and recompute the mean until all poles lie within 45°. The CNS had 406 qualifying sites, 326 grouped units and 322 units after this cutoff.
- Apply the within-site correction described by Doubrovine et al. (2019). Fit Model G by unweighted least squares using paleolatitude from the mean site and pole. For the same retained units, estimate directional scatter about the mean direction and derive paleolatitude from mean inclination.

**Tests.** The joint test compares a shared Model G curve with separate curves. The second VGP test compares the absolute magnitude of ΔS at 39.4° against its permutation distribution. The direction test compares shared and separate linear fits of corrected directional dispersion against absolute paleolatitude. This checks whether the contrast persists before converting directions to poles.

Each primary test used 10,000 permutations of whole cluster labels. Holm adjustment covered the 6 VGP tests together and the 3 direction tests separately. For a given comparison, at least one VGP test and the direction test both had to give adjusted p < 0.05. Non-rejection does not establish equality.

**Uncertainty.** The bootstrap resampled clusters within intervals, then grouped units within each selected cluster. Each replicate reapplied the cutoff and refitted the models. The 2000 replicates gave percentile intervals. Repeated units introduce a small downward bias in site-bootstrap dispersion. The cluster-only interval for C2 also lay below zero.

## Power and controls

The simulations used the observed latitudes and the pooled Model G fit. Gaussian errors combined site-bootstrap variance with excess variance estimated by the method of moments. Each scenario used 300 simulations with 999 permutations each. Power depends on this noise model and on how the curve changes.

| Comparison | Approximate magnitude of ΔS for 80% power at α = 0.05 | At 0.05/6 |
|---|---:|---:|
| CNS versus PSV10 | 4.0° | 5.0° |
| CNS versus pre-CNS | 5.0° | 5.85° |

Lowering the CNS intercept *a* gave a simulated ΔS of -3.0°, close to the observed PSV10 contrast. Power for the ΔS test remained below 80% at both thresholds. The minimum simulated differences that reached 80% power were unchanged from v1.

In separate simulations that increased *b*, the joint test reached 80% power at Δb = 0.15 against PSV10 at both thresholds. For the adjacent intervals, power stayed below 80% even at Δb = 0.15.

- **Random splits (NC1).** Across 500 random splits of PSV10 into groups of 15 and 48 studies, rejection rates at α = 0.05 were 0.056 for the joint test, 0.048 for ΔS and 0.024 for direction. This checks exchangeability within PSV10 only. Data quality may differ across eras.
- **Latitude matching (NC2).** In 200 draws, we compared PSV10 studies matched to CNS latitudes with the remaining PSV10 studies. Mean ΔS changed from -0.181° to +0.191°. Unequal latitude coverage alone did not reproduce the observed contrast. No test rejected in any draw. Heavy overlap among draws prevents an independent estimate of test size.

## Validation against published results

These checks assess the computation under the original studies’ criteria. They are separate from the primary comparison.

**Doubrovine et al. (2019).** With n ≥ 3 and no k threshold, the retained counts matched for 47/47 data sets under the 45° cutoff, the Vandamme variable cutoff and no cutoff. Corrected VGP dispersion differed by at most 0.08°. Without a cutoff, directional dispersion differed by up to 3.2° for 3 data sets. A difference in polarity handling could explain this discrepancy, but the original convention remains unchecked.

Doubrovine et al. (2019) Table S2 has an apparent inconsistency for SE Artz Bogd (NPW17-71, 117.5 Ma). The paleolatitudes of 45.8° (Lat) and 44.7° (Lat1) are close to the present site latitude of 44.4°. The mean inclination of 73.8° gives 59.9°, and the mean pole gives about 60.5°. With the other inputs held fixed, using 45.8° gives (a, b) = (11.15°, 0.212), reproducing the published CNS fit (11.1°, 0.21) at the 45° cutoff. The recomputed latitude gives (11.35°, 0.196). The change is small relative to the uncertainty in b. The cause is unknown.

**Lhuillier et al. (2024, 2025).** The checks used the authors’ directional groups. Kupol gave 21.4° for 57 units at the 45° cutoff, compared with the published 21.5°. Valunistoye gave 33.0° for 112 units without a cutoff, compared with 32.9°. At 45° both estimates were 24.2°, with 99 units retained here and 100 published. The Vandamme estimate differed by 0.3° (25.6° versus 25.3° for 103 units). The cutoff angles were 51.6° and 51°, respectively.

## Scope and limitations

- The CNS sample covers 6.66° to 68.0° absolute paleolatitude. Of 15 data sets, 9 had fewer than 25 units. Model G residual scatter exceeded within-set sampling error.
- Only 3 post-CNS data sets met the primary criteria. The public Engbers archive added studies only after we widened the age window. The literature search was incomplete and omitted post-2017 CNS data outside MagIC.
- Grouping depends on source-table order. The correct longitude of CB04 remains unverified. The primary analysis excludes it.
- The reversal-frequency analysis was exploratory. Mean pre-CNS Model G residuals were 3.97° higher for the 3 data sets aged 155–171 Ma than for the other 9 (unadjusted permutation p = 0.054). No reversal-rate model was fitted.

### Local pre-specification

[`results/prespec.json`](results/prespec.json) records the plan before any dispersion was computed from the site data. The published fits were already known. The plan was local and had no public registration. [`results/results.json`](results/results.json) records the following deviations and choices.

- The power analysis and S12 weights used standard errors from the 2000 main site resamples instead of the planned 500.
- For each selected cluster, the two-stage bootstrap drew randomly from its 2000 precomputed site resamples. This has the same distribution as fresh resampling.
- The plan left effect directions open. The simulations reduced CNS dispersion at 39.4° by lowering a, or increased b in separate scenarios.
- S7 used 121.4 Ma for the CNS base. The consulted sources give 121 Ma. No nominal age fell above 121 Ma and at or below 121.4 Ma, so the selection was identical.
- Revision 1 was post hoc, in response to review. It changed PSV10 ingestion, increased the permutation count for S10 and added S15–S18. The [pre-specification checksum](revision/checks.json) was unchanged.

## Reproduction

From the repository root, with Bash, `uv`, `curl` and internet access, run

```bash
bash code/run_all.sh
```

If the environment is absent, the script creates it and installs `code/requirements.txt`. It downloads the Doubrovine tables and 8 MagIC contributions. It checks the Doubrovine ZIP and spreadsheets against `data/*/SOURCE.txt`. For MagIC it checks the enclosed text files because the ZIP timestamps change.

The script runs unit tests and published-result checks, rebuilds the site bootstrap and reruns the fits, tests, controls, sensitivities, exploratory analysis and power simulations. It regenerates the figures and results summary. It then writes the revision comparisons, checks, Engbers selection table and revised claims. It preserves the local pre-specification and the frozen v1 files.

## File layout

| Path | Contents |
|---|---|
| `code/load_data.py`, `code/pmag.py`, `code/pipeline.py` | Input parsing, paleomagnetic calculations and common selection criteria |
| `code/tests_unit.py`, `code/validate.py` | Unit tests and published-result checks |
| `code/analysis.py`, `code/sens_boot.py` | Fits, tests, simulations and sensitivity intervals |
| `code/figures.py`, `code/collect_results.py` | Figures and results summary |
| `results/clusters_primary.csv` | Primary estimates for each data set |
| `results/raw_*.json`, `results/validation.json` | Analysis outputs and validation details |
| `results/figures/` | [Latitude curves](results/figures/fig1_dispersion_vs_latitude.png), [sensitivity analyses](results/figures/fig2_sensitivity_forest.png), [power](results/figures/fig3_power.png) and [validation](results/figures/fig4_validation_D19.png), each in PNG and PDF |
| `code/revision.py`, `code/write_claims.py` | Revision checks, study selection and claims |
| `code/compare_runs.py`, `revision/reproducibility.json` | Separate comparison of complete runs and its report |
| `revision/changes.json`, `revision/checks.json` | Old and new values, coordinate checks and study selection |
| `results/engbers_selection.csv` | Eligibility and exclusion reasons for Engbers studies |
| `results/v1_original/`, `notes/v1_original_claims.json` | Frozen v1 outputs and claims |
| `notes/claims.json`, `notes/sources.json` | Revised claims, evidence and source records |
| `log.md` | Work log and local pre-specification checksum |

## Contributor and tools

Chen-Yang Su | Stanford University | https://orcid.org/0000-0001-6071-4660 | chenyangsu | solver

Tools used: Claude Code (Claude Opus 5.5): analysis, code, simulations and figures. OpenAI Codex (gpt-6.3-astra): the written text of this issue and the README. Python packages as listed in code/requirements.txt.

## Sources used

- Cromwell et al. (2018). [PSV10: a global data set for 0-10 Ma time-averaged field and paleosecular variation studies](https://doi.org/10.1002/2017GC007318). *Geochemistry, Geophysics, Geosystems* 19, 1533–1558. Only the abstract and metadata were read.
- Doubrovine et al. (2019). [Latitude dependence of geomagnetic paleosecular variation and its relation to the frequency of magnetic reversals: observations from the Cretaceous and Jurassic](https://doi.org/10.1029/2018GC007863). *Geochemistry, Geophysics, Geosystems* 20, 1240–1279. Table S1 supplied the sites. Tables S2 and 2 supplied the validation targets.
- Engbers et al. (2024). [A global paleosecular variation database for the Paleogene: stationary secular variation behavior since the Triassic?](https://doi.org/10.1029/2023GC011203). *Geochemistry, Geophysics, Geosystems* 25, e2023GC011203. The [PSVP archive, MagIC 20507 v1](https://doi.org/10.7288/v4/magic/20507) supplied the studies screened in S15–S17.
- Lhuillier et al. (2024). [High-latitude geomagnetic secular variation at the end of the Cretaceous Normal Superchron recorded by volcanic flows from the Okhotsk-Chukotka Volcanic Belt](https://doi.org/10.1029/2023JB027550). *Journal of Geophysical Research: Solid Earth* 129, e2023JB027550. Kupol.
- Lhuillier et al. (2025). [Is the geodynamo characterized by a distinct geomagnetic secular variation regime during the Cretaceous Normal Superchron?](https://doi.org/10.1029/2024JB030928). *Journal of Geophysical Research: Solid Earth* 130, e2024JB030928. Valunistoye.
- MagIC / EarthRef. [PSV10, 19621 v5](https://earthref.org/MagIC/19621), [Kupol, 20193 v2](https://earthref.org/MagIC/20193) and [Valunistoye, 20245 v1](https://earthref.org/MagIC/20245).
- MagIC / EarthRef. Coordinate checks for [Faial, 16342 v2](https://earthref.org/MagIC/16342), [Cordillera, 17586 v3](https://earthref.org/MagIC/17586), [CB04, 18675 v7](https://earthref.org/MagIC/18675) and [the trans-Mexican volcanic belt, 19145 v5](https://earthref.org/MagIC/19145).
- OpenRSI. [Physics Commons PC-1264](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1264). Problem statement and check for earlier submissions.
