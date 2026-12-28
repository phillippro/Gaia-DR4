# Does the giant-planet distribution follow an evolving water snow line?

28 December 2026 · [Seven-page research note](Snowline_joint_population.pdf) · [中文研究方案](POSTDOC_CN.md) · [Methods](METHODS.md) · [Data sources](PROVENANCE.md) · [Result tables](RESULTS.md) · [Snow-line project](../)

**The joint Gaia DR4 and radial velocity (RV) analysis finds no robust narrow pile-up.** The data disfavor a doubling at a fixed, mass-scaled radius under the adopted selection model. A moving snow line spreads the same enhancement over many radii. The present samples have little power to detect it, and they do not establish how a broad peak moves with stellar mass.

![Likelihood profiles for the measured sample and detection power in simulations](figures/evidence.png)

## What the observations can distinguish

The broad maximum near 2.45 au reported by [Naponiello et al.](https://arxiv.org/abs/2612.39610) can coexist with these results. Here the smooth occurrence distribution and a possible 1,400-day feature vary separately for the two surveys. The question is whether an **additional narrow excess** improves the fit or the prediction for held-out stars.

| Hypothesis | Best amplitude | Fit change for a doubling | Predictive gain at fitted amplitude | Simulated power for a doubling |
|---|---:|---:|---:|---:|
| Static radius | 0.00 | −5.91 | −0.07 | 86.5% |
| Moving front, small grains | 0.00 | −0.40 | 0.00 | 10.1% |
| Moving front, grown grains | 0.00 | −1.25 | 0.00 | 11.8% |
| Early release, 0.5–1 Myr | 1.74 | +0.86 | +1.07 | 17.7% |
| Static, 5–20 Jupiter masses | 0.00 | −6.96 | −0.93 | 81.3% |
| Static, 0.5–2 Jupiter masses, RV alone | 0.00 | −2.08 | 0.00 | 43.8% |

The local multiplier is $1+A G$, where $G$ peaks at one and has a width of 0.075 dex (one standard deviation in log radius). $A=1$ doubles the density at each disk's own ice front. The fixed reference is $2.7(M_\star/M_\odot)$ au. Unless specified, the excess applies at true masses from 0.3 to below 20 Jupiter masses, within each survey's sensitivity.

[Fit changes](results/amplitudes.csv) are differences in penalized natural log likelihood relative to zero excess. Positive differences favor the extra feature. [Predictions](results/held_out.csv) hold out complete systems and use unpenalized scores. [Power](results/power_window_stress.csv) is the fraction of simulated signals detected in a separate binned test at a nominal one-sided 5% false-alarm rate, including uncertainty in the observing windows. It is a measure of sensitivity. The table rows share data.

**Why the null result is conditional.** A linearized resampling of hosts and observing windows gives a wide [central 95% range](results/linearized_bootstrap.csv) from −12.38 to +0.63 for the static doubling score at a nearby integration resolution. An independent choice of RV selection, replacing the RV term with 59 orbits on 493 California Legacy Survey (CLS) targets, gives [−4.89](results/replacement.csv). The two analyses overlap and their scores cannot be added.

## The role of disk evolution

![A solar-mass disk cools and the ice-front radius changes as a function of age](figures/disk_history.png)

At one solar mass, the fiducial radius decreases from 5.30 to 1.62 au between 0.5 and 3 Myr. Averaging a local doubling over release times and accretion rates leaves a peak enhancement of about 30% in the small-grain model. Early release gives the largest improvement of eight disk histories. In [family-wide comparisons](results/model_family.csv), about 18% of smooth-population simulations reach a score at least this large somewhere among the eight models. Centered resampling of hosts and observing windows gives about 30%.

## Which stars and companions enter?

- **Independent Gaia field.** Of 339,385 nearby stars, 786 are identified RV targets. Removing those stars and five selected orbits leaves **443 [OpenOrbit](https://arxiv.org/abs/2612.30798) candidates on 338,599 stars**. Gaia selection uses fitted masses from 5 to below 20 Jupiter masses. The model allows for true masses outside this interval and for luminous stellar companions.
- **RV parent.** The recovery experiment starts from 1,167 stars with 190,803 retained velocities. Of these stars, 1,148 have usable Gaia windows and 1,055 have Hipparcos constraints. The analysis selects **132 orbits on 117 hosts among 1,157 stars**. The [membership decisions](results/membership.csv) distinguish 96 accepted inclination fits, four RV fits with isotropic inclinations and 32 broader catalogue approximations. Both groups contribute to one population fit with separate selection models.
- **Selection uncertainty.** We reconstructed the cold RV list from Figure 1 and archive matches. The authors' exact May 2026 list and star-by-star recovery maps remain unverified. The RV inclusion model is approximate. Fifteen RV targets lack a secure DR4 cross-match. [Omitting these targets](results/second_influence.csv) changes the static doubling score by −0.045 at matched integration resolution.
- **Host mass.** Only four selected RV orbits have hosts below 0.8 solar masses. The [broad-peak fits](results/broad_peaks.csv) barely distinguish fixed radius from a linear stellar-mass scaling. A [135-position search](results/location_scan.csv) yields a grid-wide exceedance fraction of about 0.44. One freely extrapolated low-mass fit failed badly on held-out stars. Its [failure and constrained checks](results/unstable_fold.csv) are retained.

## Which measurements help?

![Period recovery for three adjoining windows around the reference snow line](figures/paired_recovery.png)

On the [89-star lower-mass pilot](results/followup.csv), 88 targets have usable astrometry. Injecting 0.5–2 Jupiter masses into the measured series near the static line increases [recovery within 5% of the period](results/intact_lines.csv) from **71.8% to 81.2%** when astrometry is added. On the [136 known reference orbits](results/reference_summary.csv), the corresponding counts after subtracting other fitted components are 93 and 94. These are recovery checks on existing signals.

For [57 stars with a second RV record](results/second_hosts.csv), 8,975 additional velocities extend the time coverage. In [4–10 au injections](results/second_recovery.csv) with projected masses from 0.3 to below 20 Jupiter masses, recovery rises from **18.5% to 38.2%** with the extra RV record and to **39.0%** after adding astrometry. Restricting to 0.5–2 true Jupiter masses gives 14.4%, 27.6% and 27.5%. Astrometry also constrains inclination and true mass.

[Replay of 65,382 CLS injections](results/cls_replay_summary.csv) gives 64.7% recovery for the archived labels within 5% in period. The local search gives 73.1% with independent noise, 69.6% with correlated noise and 57.0% on the original measurements. This calibration gap and the scarcity of lower-mass hosts motivate the [next tests](POSTDOC_CN.md).

## Reproduce the public analysis

Start in this directory. The integrity check uses Python 3.9 or later and its standard library. The population replay requires NumPy and SciPy. Dependency installation can be done separately. All analysis commands run offline.

```sh
python3 -B check_release.py
python3 -m pip install -r requirements.txt
python3 -B run.py
```

- `run.py` rebuilds the disk histories, refits the six comparisons in the table and their contributing surveys, and repeats the 22 power simulations. `--only fit` and `--only power` run each part separately.
- `python3 -B run.py --all --out ../joint-recomputed` checks all 50 fit rows for the 18 combinations of template and mass range. The output directory must be new. Without `--out` the calculations use a temporary directory.
- To rebuild the six figures and PDF, install `requirements-render.txt` and run `python3 -B render.py ../joint-rendered` with a new destination. The report uses the published result tables.
- [Provenance and verification](PROVENANCE.md) explain the numerical inputs and the tests that still require upstream observations. The public replay starts with derived integration points. Individual RV measurements, astrometric scans and full orbital chains are excluded.

[Design choices](DESIGN.md) · [Model and limitations](METHODS.md) · [Table guide](RESULTS.md) · [Previous sample-selection study](../review_20261228/) · [SHA-256 manifest](SHA256SUMS)
