# PC-1264 | Paleosecular variation across the Cretaceous Normal Superchron

**The pre-specified analysis found no detectable difference between the Cretaceous Normal Superchron (CNS) and any comparison interval.** The rule required rejection in both virtual geomagnetic pole (VGP) space and direction space. No VGP test passed the Holm threshold. The direction test alone passed for the preceding interval and for 0–10 Ma.

At 39.4° absolute paleolatitude, estimated CNS dispersion was 13.9° (95% CI 11.65° to 15.27°), compared with 16.75° (15.2° to 17.43°) for 0–10 Ma. The lower CNS estimate is suggestive only. This partial result gives a latitude curve and uncertainty under common selection criteria. It leaves open whether the field had a distinct regime during the CNS.

## Primary comparisons

ΔS is the CNS estimate minus the comparison estimate at 39.4°, the median absolute paleolatitude of the CNS data sets. The table gives two-stage bootstrap 95% confidence intervals and Holm-adjusted permutation p values. The intervals have no adjustment for multiple comparisons.

| Comparison interval | ΔS in degrees (95% CI) | Joint VGP p | ΔS p | Direction p |
|---|---:|---:|---:|---:|
| Pre-CNS | -1.788 (-4.865 to 1.144) | 0.104 | 0.6 | 0.0372 |
| PSV10, 0–10 Ma | -2.856 (-4.947 to -0.7239) | 0.0858 | 0.0858 | 0.0372 |
| Post-CNS | -2.656 (-6.854 to 3.19) | 0.6 | 0.6 | 0.147 |

**CNS versus 0–10 Ma.** ΔS stayed negative in all 11 alternative configurations and in all 78 leave-one-out fits (-3.2° to -2.31°). The descriptive direction-space fit also gave a lower Model A equatorial dispersion for the CNS, Δs₀ = -4.647° (95% CI -7.606° to -1.386°). Only 2 of 13 sensitivity analyses met the decision rule. S10 added Kupol to the CNS and Valunistoye to the post-CNS interval. S11 combined PSV10 studies into 42 localities. Lhuillier et al. (2024) also found lower dispersion at high latitudes late in the CNS. The comparison here uses a midlatitude estimate from a fit across data sets.

**CNS versus the preceding interval.** The fitted CNS curve starts lower and rises more steeply. The shape difference is suggestive. The pre-CNS data span only 16.6° to 54.0°, and b reaches its lower bound. The resulting estimates of Δa and Δb are strongly correlated. No sensitivity analysis gave a Holm-adjusted p < 0.05 for ΔS. The primary decision agrees with the qualitative conclusion of Doubrovine et al. (2019), who compared overlapping confidence regions.

**CNS versus the following interval.** Only 3 post-CNS data sets qualified. The comparison is uninformative. Under the simulated null, the joint test rejected at a rate of 0.183, above the nominal size of 0.05. Power for ΔS stayed below 0.4 even at the largest simulated contrast of 3.83°.

## Estimating the latitude curve

Model G describes the angular dispersion of VGPs after correction for within-site scatter. For absolute paleolatitude λ in degrees, **S(λ) = √(a² + (bλ)²)**. Here a is equatorial dispersion in degrees and b is dimensionless. Parentheses give two-stage bootstrap 95% confidence intervals.

| Interval | Data sets | Retained units | a (°) | b | S(39.4°) (°) |
|---|---:|---:|---:|---:|---:|
| CNS | 15 | 322 | 8.808 (5.032 to 11.48) | 0.2728 (0.1699 to 0.3311) | 13.9 (11.65 to 15.27) |
| Pre-CNS | 12 | 522 | 15.68 (10.97 to 16.64) | 0.0 (0.0 to 0.3115) | 15.68 (12.87 to 17.67) |
| PSV10 | 63 | 1560 | 13.1 (11.15 to 14.27) | 0.2651 (0.2002 to 0.3076) | 16.75 (15.2 to 17.43) |
| Post-CNS | 3 | 46 | 16.43 (0.0 to 19.53) | 0.05113 (0.0 to 0.3654) | 16.55 (10.79 to 19.89) |

**Selection.** The primary analysis uses nominal ages from Doubrovine et al. (2019). The CNS spans 84–126 Ma, pre-CNS covers ages above 126 through 198 Ma, and post-CNS covers 74 Ma up to but excluding 84 Ma. Each data set in Table S1 and each PSV10 study formed a separate cluster. The same steps applied to every interval.

- Remove duplicate rows within clusters. Require at least 4 samples per site and Fisher precision k ≥ 50.
- To limit serial correlation, merge consecutive site means when an equal-precision F test fails to reject a common mean at α = 0.05. Keep clusters with at least 10 units after grouping. This step assumes that row order in the source tables follows stratigraphy.
- Recompute VGPs from site coordinates and directions. Align polarities to the cluster’s principal axis. Remove the farthest pole and recompute the mean until all poles lie within 45°. The CNS had 406 qualifying sites, 326 grouped units and 322 units after this cutoff.
- Apply the within-site correction described by Doubrovine et al. (2019). Fit Model G by unweighted least squares using paleolatitude from the mean site and pole. For the same retained units, estimate directional scatter about the mean direction and derive paleolatitude from mean inclination.

**Tests.** The joint test compares a shared Model G curve with separate curves. The second VGP test compares the absolute magnitude of ΔS at 39.4° against its permutation distribution. The direction test compares shared and separate linear fits of corrected directional dispersion against absolute paleolatitude. This checks whether the contrast persists before converting directions to poles.

Each test used 10,000 permutations of whole cluster labels. Holm adjustment covered the 6 VGP tests together and the 3 direction tests separately. For a given comparison, at least one VGP test and the direction test both had to give adjusted p < 0.05. Non-rejection does not establish equality.

**Uncertainty.** The bootstrap resampled clusters within intervals, then grouped units within each selected cluster. Each replicate reapplied the cutoff and refitted the models. The 2000 replicates gave percentile intervals. Repeated units introduce a small downward bias in site-bootstrap dispersion. Resampling clusters alone gave a similar interval for the CNS minus PSV10 contrast (-4.767° to -0.9646°).

## Power and controls

The simulations used the observed latitudes and the pooled Model G fit. Gaussian errors combined site-bootstrap variance with excess variance estimated by the method of moments. Each scenario used 300 simulations with 999 permutations each. Power depends on this noise model and on how the curve changes.

| Comparison | Approximate magnitude of ΔS for 80% power at α = 0.05 | At 0.05/6 |
|---|---:|---:|
| CNS versus PSV10 | 4.0° | 5.0° |
| CNS versus pre-CNS | 5.0° | 5.85° |

Lowering the CNS intercept *a* gave a simulated ΔS of -3.0°, close to the observed PSV10 contrast. Power for the ΔS test alone was about 0.74 at α = 0.05 and 0.40 at 0.05/6, the strictest Holm threshold.

In separate simulations that increased *b*, the joint test reached 80% power at Δb = 0.15 against PSV10 at both thresholds. For the adjacent intervals, power stayed below 80% even at Δb = 0.15.

- **Random splits.** Across 500 random splits of PSV10 into groups of 15 and 48 studies, rejection rates at α = 0.05 were 0.052 for the joint test, 0.048 for ΔS and 0.034 for direction. This checks exchangeability within PSV10 only. Data quality may differ across eras.
- **Latitude matching.** In 200 draws, PSV10 studies matched to CNS latitudes were compared with the remaining PSV10 studies. Mean ΔS was -0.181° (SD 0.6571°). Unequal latitude coverage alone did not reproduce the observed contrast. The matched draws overlapped heavily, so the 0/200 rejections for ΔS give no independent estimate of test size.

## Validation against published results

These checks assess the computation under the original studies’ criteria. They are separate from the primary comparison.

**Doubrovine et al. (2019).** With n ≥ 3 and no k threshold, the retained counts matched for 47/47 data sets under the 45° cutoff, the Vandamme variable cutoff and no cutoff. Corrected VGP dispersion differed by at most 0.08°. Without a cutoff, directional dispersion differed by up to 3.2° for 3 data sets. A difference in polarity handling could explain this discrepancy, but the original convention remains unchecked.

Doubrovine et al. (2019) Table S2 has an apparent inconsistency for SE Artz Bogd (NPW17-71, 117.5 Ma). The paleolatitudes of 45.8° (Lat) and 44.7° (Lat1) are close to the present site latitude of 44.4°. The mean inclination of 73.8° gives 59.9°, and the mean pole gives about 60.5°. With the other inputs held fixed, using 45.8° gives (a, b) = (11.15°, 0.212), reproducing the published CNS fit (11.1°, 0.21) at the 45° cutoff. The recomputed latitude gives (11.35°, 0.196). The change is small relative to the uncertainty in b. The cause is unknown.

**Lhuillier et al. (2024, 2025).** The checks used the authors’ directional groups. Kupol gave 21.4° for 57 units at the 45° cutoff, compared with the published 21.5°. Valunistoye gave 33.0° for 112 units without a cutoff, compared with 32.9°. At 45° both estimates were 24.2°, with 99 units retained here and 100 published. The Vandamme estimate differed by 0.3° (25.6° versus 25.3° for 103 units). The cutoff angles were 51.6° and 51°, respectively.

## Scope and limitations

- The CNS sample covers 6.66° to 68.0° absolute paleolatitude. Of 15 data sets, 9 had fewer than 25 units. Model G residual scatter exceeded within-set sampling error. The estimated excess variance was 9.09 deg² for the pre-CNS comparison and 10.5 deg² for PSV10.
- The Engbers et al. (2024) Paleogene data were unavailable. The analysis also omits post-2017 CNS data outside MagIC. The literature search was incomplete.
- The reversal-frequency analysis was exploratory. Mean pre-CNS Model G residuals were 3.97° higher for the 3 data sets aged 155–171 Ma than for the other 9 (unadjusted permutation p = 0.054). No reversal-rate model was fitted.

### Local pre-specification

[`results/prespec.json`](results/prespec.json) records the plan before any dispersion was computed from the site data. The published fits were already known. The plan was local and had no public registration. [`results/results.json`](results/results.json) records the following deviations and choices.

- The power analysis and S12 weights used standard errors from the 2000 main site resamples instead of the planned 500.
- For each selected cluster, the two-stage bootstrap drew randomly from its 2000 precomputed site resamples. This has the same distribution as fresh resampling.
- The plan left effect directions open. The simulations reduced CNS dispersion at 39.4° by lowering a, or increased b in separate scenarios.
- S7 used 121.4 Ma for the CNS base. The consulted sources give 121 Ma. No nominal age fell above 121 Ma and at or below 121.4 Ma, so the selection was identical.

## Reproduction

From the repository root, with Bash, `uv`, `curl` and internet access, run

```bash
bash code/run_all.sh
```

The repository includes only the `data/*/SOURCE.txt` records for the inputs. The script creates the `uv` environment if absent and installs the packages in `code/requirements.txt`. It calls `code/download_data.py` to fetch every input (about 7 MB) and check the files against those records. MagIC rebuilds each ZIP on request, so the downloader checks the enclosed `.txt` file. For the Doubrovine deposit, it checks the ZIP and extracted spreadsheets.

The script runs the unit tests and validation, recomputes the bootstrap, and reruns the comparisons, controls, sensitivity analyses, exploratory analysis and power simulations. It regenerates the figures and results summary. It preserves the original local pre-specification.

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
| `log.md` | Work log and local pre-specification checksum |

## Contributor and tools

Chen-Yang Su | Stanford University |  | chenyangsu | solver

Tools used: Claude Code (Claude Opus 5.5): analysis, code, simulations and figures. OpenAI Codex (gpt-6.3-astra): the written text of this issue and the README. Python packages as listed in code/requirements.txt.

## Sources used

- Cromwell et al. (2018). [PSV10: a global data set for 0-10 Ma time-averaged field and paleosecular variation studies](https://doi.org/10.1002/2017GC007318). Only the abstract was read. The site data came from MagIC.
- Doubrovine et al. (2019). [Latitude dependence of geomagnetic paleosecular variation and its relation to the frequency of magnetic reversals: observations from the Cretaceous and Jurassic](https://doi.org/10.1029/2018GC007863). Table S1 supplied the site data. The descriptions of Model G, the Vandamme variable cutoff and the within-site correction come from this paper.
- Engbers et al. (2024). [A global paleosecular variation database for the Paleogene: stationary secular variation behavior since the Triassic?](https://doi.org/10.1029/2023GC011203). Background on reversal frequency.
- Lhuillier et al. (2024). [High-latitude geomagnetic secular variation at the end of the Cretaceous Normal Superchron recorded by volcanic flows from the Okhotsk-Chukotka Volcanic Belt](https://doi.org/10.1029/2023JB027550). Kupol.
- Lhuillier et al. (2025). [Is the geodynamo characterized by a distinct geomagnetic secular variation regime during the Cretaceous Normal Superchron?](https://doi.org/10.1029/2024JB030928). Valunistoye.
- MagIC / EarthRef. [PSV10, 19621 v5](https://earthref.org/MagIC/19621), [Kupol, 20193 v2](https://earthref.org/MagIC/20193) and [Valunistoye, 20245 v1](https://earthref.org/MagIC/20245).
- OpenRSI. [Physics Commons PC-1264](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1264). Problem statement and check for earlier submissions.
