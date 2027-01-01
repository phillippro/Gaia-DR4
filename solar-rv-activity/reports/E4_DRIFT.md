# E4 drift follow-up: independent-star calibration fails its held-out test

2026-09-26. Nodes n40 and n45 only; nice 10, at most 16 workers for extraction and 8 threads for modelling. No heavy computation on mgmt or the Mac. Code and frozen protocol: `E4_drift_code/`; complete contract series and machine-readable audits: `E4_drift_out/`.

**The attempted instrumental shape correction does not rescue tau Ceti.** The independent-star predictor increases held-out nightly shape energy by 2.36%, and the frozen network after that correction has a 300 d formal limit of 8.18 m/s versus 1.53 m/s for matched raw LBL. The only small improvement comes from target-specific Ca H/K regression without the network: 1.508 versus 1.533 m/s, with neither annual nor semiannual amplitude increasing. That 1.6% formal improvement is not evidence of a significant gain or an instrumental solution.

The earlier statement that the 5.5x excess slow shape variability is *the instrumental cause* of failed transfer was stronger than the evidence. This experiment does not identify a transferable instrumental common mode. Instrument drift remains possible; stellar variability, continuum/order merging, template mismatch and source-specific observing effects remain alternatives.

## Data recovered before launching anything

The previous HD20794 download had finished (`DONE_DL_20794`) and was no longer running. It left 2343 FITS files from a 7847-row archive catalogue, with 11 transfer failures recorded in the log. Existing files were reused; nothing was downloaded again. Of these, 1873 pass the old E4 RV-catalogue/quality cuts on 638 nights. All 1873 were successfully extracted using the existing 2406-line Doppler-invariant pipeline and a separate 180-spectrum, time-distributed template. Median line-depth ratio to the Sun is 0.968. After the independent-star spectral-quality cut, 625 reference nights remain.

| reference fibre era | nights | BJD coverage | largest gap |
|---|---:|---|---:|
| pre-upgrade | 528 | 2452937.78–2457065.60 | 350 d |
| post-upgrade | 97 | 2457255.79–2459866.76 | 1333 d |

Support requires a reference night within 365 d and a target epoch inside the reference span of the same fibre era. No interpolation crosses the fibre upgrade. This selects **580 target nights** from the original 605. Every row below uses identical exposures after the raw-control clipping mask, identical weights, exact identical nightly BJDs and identical nightly errors. The old 605-night numbers in E4_realstar.md are not the comparator for this experiment.

## Fixed experiment and admissibility

`E4_drift_code/PROTOCOL.md` fixes the design before new RV scores were inspected. Reference spectra are compressed to four line-depth quartile mean profiles, giving 128 shape coordinates. Three PCA scores per fibre era are smoothed with a 365 d Gaussian, truncated at three widths. A ridge-1 map from these independent-star coordinates to tau Ceti's full line-window residuals is fitted without any target RV, leaving each 365.25 d target block out with 30 d embargo. Training uses one mean per night. Each target injection cache independently refits the shape map.

The negative control circularly shifts the reference shape-score sequence by half its nights within each fibre era, preserving its dates. This is a diagnostic for contemporaneous alignment, not a calibrated randomization p-value. The model rank, smoothing width and ridge strength were not changed after inspecting this control or any RV score.

The frozen `v2_calaug_solarmeta` ensemble is then applied to the calibrated target shapes. No BN adaptation or variant sweep was performed. This network's simulator uses upstream solar-label calibration; its weights are not independent of solar labels in the broader causal sense.

The calibration uses reference times, so the resulting method is an **instrument-calibration hybrid reference, not pure class N**. Shift-invariant R cannot identify the achromatic instrumental RV zero point, which has been projected out. Accordingly, the honest drift-only RV ablation is the unchanged raw LBL, with the shape-energy diagnostic reported separately. No unmeasured RV drift is subtracted.

Ca-only and network-plus-Ca ablations fit two coefficients to the observed target RV, separately in held-out 365.25 d blocks with 30 d embargo. Predictor units are template mean continuum-normalized Ca-core intensity times `(1 + template-relative core index)`, with a fixed numerical scale of 0.001 and ridge 1. **This is a template-scaled continuum core-flux proxy, not an absolute surface flux or a calibrated Mount Wilson S index.** It avoids target-to-Sun variance matching but does not complete an absolute chromospheric-flux calibration. The median held-out coefficients are −36.8 and −192.2 m/s per continuum-flux-proxy unit for K and H; they are target-specific, not transferred solar coefficients.

Group offsets, a linear slope, and free annual, semiannual and 400 d sine/cosine nuisance terms are fitted simultaneously with Ca. Only the Ca contribution is subtracted: the fitted trend and sinusoidal terms stay in the output. These are target-RV-calibrated reference rows, not a spectral network that works independently on each exposure.

## Independent shape test: failed

Energy is squared residual shape after removing a training-era mean, measured on held-out target blocks. An improvement would have ratio below 1.

| weighting | contemporaneous reference | noncontemporaneous reference |
|---|---:|---:|
| per exposure | 1.00660 | 1.00493 |
| equal-night mean shapes | **1.02360** | **1.02454** |

The contemporaneous model is slightly less bad under equal-night weighting, but both make the prediction worse than the mean-only baseline. The test supplies no validated common-mode instrumental correction. Equal-night weighting avoids giving the asteroseismology campaigns hundreds of times the weight of an ordinary night.

## Matched RV and injection results

P300 is the formal 5-sigma sinusoid-amplitude uncertainty evaluated at exactly 300 d under each control's refitted benchmark covariance. It is not a demonstrated injection-recovery threshold on this star. No Agatha detection claims are made. Signed keep is `K_rec cos(phase_rec − phase_inj)/K_inj`, from the difference of separately refitted data-level-injected and control pipelines. The common injection periods are 25.3, 87 and 224.7 d.

| row | RMS 1/10/100 d (m/s) | P300 (m/s) | signed keep x1 | signed keep x2 |
|---|---|---:|---|---|
| raw LBL / drift-only | 2.318/1.845/1.675 | **1.533** | 1.005/0.975/0.958 | 1.005/0.981/0.968 |
| frozen network, original shapes | 17.630/17.063/8.269 | 6.469 | 1.005/0.975/0.958 | 1.004/0.981/0.968 |
| frozen network, calibrated shapes | 17.848/17.305/8.808 | **8.184** | 1.005/0.975/0.958 | 1.005/0.981/0.968 |
| **Ca H/K only** | **2.295/1.812/1.718** | **1.508** | **1.005/0.980/0.971** | **1.005/0.986/0.980** |
| calibrated shapes + frozen network + Ca | 17.568/17.008/8.629 | 6.892 | 1.005/0.980/0.970 | 1.004/0.986/0.980 |

`REF_shape_drift_Ca` is the historical on-disk tag of the Ca-only ablation; the shape correction does not affect it. Its small improvement must not be credited to drift correction. The uncorrected baseline already has keep below one at the longest injected period because the existing group-offset convention affects sampled injections. The shape-calibrated network changes signed keep by under 0.001 from that matched raw baseline. Ca-only x1 phase errors are +0.015, +0.014 and −0.067 rad. Full signed/norm responses and phases for every row and amplitude are in `audit_extended.json`.

The original spectra had already been shifted and remeasured for both injection amplitudes in E4. This follow-up reused those finished spectral caches, then refit all newly introduced shape maps and Ca coefficients separately for each cache. It did not add planets to final RVs. The reference star is unchanged by an injection into tau Ceti. Templates retain the earlier E4 transductive/frozen-template convention.

### Annual safety gate, including covariance sensitivity

Amplitudes are fitted simultaneously with the fixed 950, 25.3 and 87 d terms as in E4. Values are K ± sigma_K in m/s. The fixed-L0 covariance gives common comparison weights; its error bars are not a valid detection significance for the far noisier network rows.

| row | annual, own covariance | half-year, own covariance | annual, fixed raw covariance | half-year, fixed raw covariance |
|---|---|---|---|---|
| raw LBL | 0.726 ± 0.580 | 0.104 ± 0.328 | 0.726 ± 0.580 | 0.104 ± 0.328 |
| original-shape network | 2.774 ± 3.125 | 2.633 ± 2.214 | 1.756 ± 0.638 | 3.562 ± 0.329 |
| calibrated-shape network | 1.687 ± 2.854 | 3.153 ± 2.505 | 3.236 ± 0.638 | 4.011 ± 0.328 |
| **Ca only** | **0.685 ± 0.617** | **0.068 ± 0.290** | **0.710 ± 0.621** | **0.061 ± 0.290** |
| calibrated-shape network + Ca | 3.565 ± 2.288 | 2.874 ± 2.558 | 3.561 ± 0.626 | 3.913 ± 0.328 |

The Ca-only row passes the predeclared *directional* gate under either covariance convention: P300 improves by 0.0245 m/s (1.6%), and both amplitudes decrease. The gain is small, the annual errors are large, the 100 d scatter becomes worse, and no uncertainty on the P300 difference was calibrated. **Do not promote this to a significant sensitivity improvement.** All network rows fail the gate by large margins.

## What is resolved and what remains

The finished independent-star data have been recovered, a fixed instrumental-shape hypothesis has been tested with held-out target spectra and a time-displaced reference control, the network and Ca ablations have been evaluated on exactly matched nights, and signed end-to-end injection responses have been checked. This particular common-mode correction is rejected.

The real-star transfer problem remains unresolved. A new model should first establish an out-of-sample instrument signature from calibration exposures or several reference stars, preferably with wavelength/line-spread-function operators tied to the observed detector frame rather than assuming common residual profiles in two different stellar rest frames. That is a proposed next experiment, not a demonstrated solution. Absolute per-star Ca calibration also remains to be supplied. No result here demonstrates preservation of untested long-period planets or the secular-acceleration signal.

## Reproduction and files

- `E4_drift_code/e4_{common,meta,template,cache}.py`: HD20794 adaptations; existing tau Ceti code preserved as `tc_common.py` and `tc_methods.py`.
- `run_drift.sh` waits for `CACHE PASS DONE`, then runs `drift_test.py`; `shape_nightly.py` performs the equal-night control audit; `run_post.sh` waits for completion and runs `post_audit.py`.
- `E4_drift_out/audit.json`, `audit_extended.json`, `shape_nightly.json`: full primary and referee metrics.
- Each `E4_drift_out/<row>/` has README, metrics and `rv_daily.dat`, `rv_daily_inj.dat` (x1), `rv_daily_inj1.dat`, `rv_daily_inj2.dat`.
- Cluster reference cache: `~/Documents/projects/dwarfs/data/HD20794_spectra/cache/`. Large spectra/caches remain on the cluster. All follow-up jobs finished; no extra download or Agatha sweep is left running by this agent.
