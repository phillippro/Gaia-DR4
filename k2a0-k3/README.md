# Gaia DR4 K2A0 third-orbit search

**No new companion is confirmed.** The December 2026 search covered 1,102 systems and 99,339 along-scan transits. It flagged 47 systems with converged fits and ΔBIC > 20, including 21 outside the original 34-source shortlist. We checked those 47 systems and the original 41-day target against archival data.

Start with the [six-target validation](survey/validation/ground/deep/REPORT.md). When the third period was selected again using the training observations, the three-orbit search gave higher total prediction error for **all six stars**. Only two of 27 converged comparisons both recovered the proposed period within 5% and improved the held-out prediction. One of the two was at the 1,500-day search limit.

| Question | Results and data |
|---|---|
| Which systems were screened? | [Survey results](survey/RESULTS.md) · [All 1,102 systems](survey/output/all_systems.csv) · [21 additional flags](survey/output/additional_signals.csv) · [Methods](survey/METHODS.md) |
| Which stars have independent observations? | [Archive search](survey/validation/ground/REPORT.md) · [Inventory for 48 targets](survey/validation/ground/results/inventory.csv) · [Hipparcos matches](survey/validation/ground/results/hipparcos.csv) |
| Do the periods predict new measurements? | [Six-star report](survey/validation/ground/deep/REPORT.md) · [Fold scores](survey/validation/ground/deep/results/blind.csv) · [Joint fits](survey/validation/ground/deep/results/pi/joint.csv) |
| Why follow StKM 1-1369? | [41-day field calibration](field-test/RESULTS.md) · [中文报告](field-test/output/pdf/Gaia_K3_Field_CN.pdf) · [2027 model comparison dates](survey/validation/ground/deep/results/paired.csv) |

For StKM 1-1369, a targeted 2+2 fit in the 39–44 day window lowered held-out astrometric RMS by 12.8% relative to a triple. The wider period search recovered the proposed period in one of five folds and lost that comparison. The two tests use different models, period information and masks. The 2027 dates compare velocity predictions at 16:00 UTC and require local visibility checks.

Download the [offline explorer](survey/output/explorer.html) and open it in a browser to search by Gaia ID, Hipparcos ID or target name. Keep the surrounding directory structure for links to reports. Read Gaia source IDs as strings to preserve all digits.

## Check the published results

Run from `k2a0-k3/` in a fresh checkout with the original line endings. The first check uses only the Python 3.9+ standard library.

```sh
python3 verify_followup.py
```

For the offline replay, use an isolated Python environment on Linux or macOS with a C++17 compiler. Node.js enables the optional explorer interaction checks.

```sh
python3 -m pip install -r requirements-followup.txt
python3 verify_followup.py --replay
```

The [manifest](FOLLOWUP_SHA256SUMS) covers the follow-up files and the historical inputs the replay needs. The replay uses a temporary directory to merge saved cluster results, rebuild the explorer, rescore the field solutions, recheck the archive matches and repeat selected velocity and scheduling calculations. It checks the stored prediction and joint-fit statistics without refitting the entire survey.

For new fits, see the [survey pipeline](survey/README.md), [six-target methods and spectrum retrieval](survey/validation/ground/deep/METHODS.md) and [field experiment](field-test/README.md). The raw full-survey epoch downloads and 28 optional spectrum and wavelength files are external. The reduced tables and six-target observations needed for the offline checks are included.

---

## Original residual survey and local eccentric K3 fits

The following notes describe the earlier analysis in this directory. Its scripts and measurements remain available for comparison with the [original survey audit](survey/legacy/Survey.md).

Target Gaia DR4 1310908754150989824. The 41-day component improves a local kinematic fit, but the compact dark Jacobi four-body architecture is dynamically disfavoured. A fitted photocentre signal alone does not establish a companion.

### Run
Use Python 3.12 on Linux. Install requirements.txt and run bash pipeline.sh in this folder. Input columns in al.dat are TCB days from J2017.5, scan angle in radians, AL position and formal error in mas, and AL parallax factor. rv.dat contains time, velocity and error in km/s. apogee.csv contains the four DR17 visits for 2M16375183+2831560 (VizieR III/286/allvis, VHelio and e_RV, JD assumed UTC). Its times include an approximate barycentric correction. No Hipparcos match in the new reduction or DR3 crossmatch. No artificial Hipparcos constraints. Observations are fixed inputs, independent of the catalogue orbit summaries.

Run bash all.sh to request the full sample from ESA TAP and Gaia@AIP, then screen each system. Network jobs may require retries. Only rerun from a clean directory or the same fixed catalogue. getal.py uses the HipDR4 downloader in this repository. The offline bundle supplies the frozen results, FITS extracts and per-transit residuals. With those inputs start from full.py after moving cached res aside. Baseline trials use 499 simulations of each noise model. In the published snapshot a pilot subset had extra trials from validate.py, refine.py and finish.py before retry.py. Monte Carlo columns and optimizer termination can vary. Only compare rows with status ok and in_band true. Convergence here is a local numerical test, not an astrophysical validation.

### Inference
model.py ties RV and AL with a dark photocentre at a 28.70274 mas distance scale and freely fits the astrometric parallax. It analytically integrates common flat offsets for position, motion, parallax, scan harmonics 3 and 5 and the Gaia RV zero point. The two instruments have separate RV offsets and noise. The K2 and K3 models share priors. The code uses a signed inclination for the outer orbit. Negative i means positive |i| and adding pi to both omega and node.

bayes.py anneals from a common Gaussian proposal with adaptive resampling and differential evolution. Three independent seeds per model. The third frequency is uniform within half a Fourier interval of either seed. Eccentricity is uniform from 0 to 0.9, photocentre semimajor axis log uniform from 0.002 to 0.5 mas, orientation isotropic and phase uniform. Known modes have local priors as coded in lo/hi with unwrapped angle windows. Log evidences share an arbitrary additive constant. Compare differences only. apogee.py updates by marginalizing an independent velocity offset and log-uniform noise from 0.03 to 2 km/s. rejuvenate.py runs 120 joint posterior moves. Evidence remains conditional on the local search windows and jitter assumptions. The search and the follow-up share the same Gaia data.

The columns of the q arrays are two sets of (P days, e, Tp days relative J2017.5, alpha mas, inclination, omega, node), log AL jitter and log Gaia RV jitter, then a third orbital set for K3. Angles in radians. jdynamics.py converts to Jacobi coordinates and runs REBOUND IAS15. Stop at 100 yr, encounter below 0.005 au, escape beyond 10 au, osculating e >= 1 or fractional semimajor-axis change above 50 percent, checked at 0.05 yr for the orbital elements. An early stop flags strongly perturbed systems, not necessarily an actual ejection. It is not a photodynamical posterior or a test of all hierarchical configurations.

Based on ESA Gaia data processed by DPAC and delivered through ESA and Gaia@AIP. APOGEE-2 DR17 data from SDSS via VizieR. Please follow the original data attribution and citation guidance for scientific use.

### Frozen survey snapshot
K2A0_1102.csv contains all 1102 unique targets, 99339 transits, 1047 pairs of converged fits and 55 rows marked recheck. One joint refinement moved outside 10–1500 days. The conservative trial proxy is the larger of a day-block residual sign randomization and a white-noise test, each maximized over frequency and multiplied by 1102 in p_family_proxy. A floor of 1/500 precludes family-wise claims for most rows. These are signal diagnostics only. P1 and P2 are catalogue periods, P3 is the grid period and jointP the refined one. deltaBIC is BIC(K2) minus BIC(K2 + a circular orbit). Times in days and photocentre amplitudes in mas.

After downloading the astrometry, getrv.py and prep.py regenerate rv.dat and al.dat. The Gaia RV data consist of 64 validity-flagged epochs, not a duplicate of the SB1 summary. The four APOGEE velocities in apogee.csv were extracted from VizieR. The posterior tables contain 2.5, 16, 50, 84 and 97.5 percentiles. Masses in Jupiter masses assume a dark Jacobi hierarchy and primary mass 0.804 +/- 0.015 solar masses. No stable K3 mass estimate is established. The high-eccentricity 41-day posterior loses dynamical viability under that interpretation. This screen does not rule out 2+2 architectures, blending or a different dynamical solution.
