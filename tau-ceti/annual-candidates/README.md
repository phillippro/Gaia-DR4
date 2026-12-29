# Annual AL offsets in 97 Gaia DR4 planet candidates

This folder extends the τ Ceti geometry study to the substellar crossmatch dated 2026-12-22. It uses real ESA DR4 epoch astrometry for 97 distinct hosts (8,757 transits). A candidate is defined here by a catalogue period of 300–450 days and a nominal dark-companion mass below 13 Jupiter masses. This is a selected colour–magnitude and astrometric-quality sample. It is neither the raw catalogues nor a list of confirmed planets.

## Hierarchical calibration follow-up

[Reference-star calibration, held-year tests and matched injections](hierarchical/) · 16,603 non-target reference intercepts and 1,000 verified gate-switching stars (300 shared). The follow-up separates shrinkage from the predicted offset mean and compares exact 1% empirical false-positive operating points.

## Reproduction

Use Python 3.12 in this directory. Run `python -m pip install -r requirements.txt`, then `python download.py` to fetch the 97 public ESA DR4 data products and `bash clean.sh` to reduce and fit them. The offline bundle already contains the original raw CSVs. Use `sha256sum -c raw.sha256` to verify those originals. ESA may change serialization. For an offline rerun from the reduced visits use `bash run.sh`. Delete the generated sim/ cache after changing assumptions. All scripts are local except download.py. Keep source_id as int64, never a spreadsheet floating-point number.

The exact catalogue input is targets.csv. To regenerate it run `python select_targets.py /path/to/OpenOrbit_DR4_NSS/candidates.parquet` with the archived OpenOrbit_DR4_NSS_analysis crossmatch. It uses the base o_ok / n_ok flags, a common host mass estimated from absolute G, nominal mass from each astrometric mass function, parallax S/N ≥10, angular semimajor axis and period S/N ≥5. No yearly period veto. OrbitalAlternative entries and six flagged OpenOrbit entries are retained and identified. clean is the existing strict photometric and companion-contamination screen. For shared hosts the pooled analysis uses NSS first, and corr.py checks the reverse choice. Separate rows for both fits remain in catalogue_fits.csv.

## Outputs and interpretation

* corr.csv contains rank tests and one-sided diagonal concentration tests. Compare x = abs(sin beta) and y = abs(cos i). The 0.1 proximity threshold and 345–385 d window are exploratory. sensitivity.csv varies this tolerance. Permutation holds the empirical marginal distributions fixed and does not simulate catalogue selection.
* reduce.py uses AGIS-used AF1–9 measurements and at least three per transit. After a preliminary five-parameter solve, trim one residual per tail when there are at least five and average. Restore the fitted position at a central CCD. Apply the same averaging weights to gate indicators. Model 0 has five astrometric parameters, model 1 adds a free AL intercept per star, model 2 adds gate fractions with ≥3 equivalent visits against the dominant gate. Rare gates share the baseline. Model 2 equals model 1 for 68 stars.
* fit.py profiles phase and four Thiele–Innes coefficients at catalogue P,e, refitting astrometry in every case. Equal transit weights, common fitted variance. bic is BIC(no orbit) minus BIC(orbit) within the same nuisance model. offsets.csv separately compares nuisance models with the orbit already present. fits.csv includes conditional sign-bootstrap intervals (300 draws with visits linked by gaps ≤1 day, 32 phase trials). Mass assumes no companion light and fixed host mass. local.csv lets P move ±5% and e range from 0 to 0.97, using three phase starts and a bounded simplex fallback for unconverged solutions. Check success and edge before interpreting. No global multimodal inference, perspective acceleration, RV or luminous-binary treatment. No correction for prior catalogue selection.
* joint.csv uses one row per host. Column suffix 0/1/2 indicates model. For example mass162 is the model 2 lower (16th percentile) mass estimate. blind flags are maxima over a circular orbit grid, not the conditional BIC test.
* injection.py uses the model 2 residuals with leverage correction and random block signs. It calibrates a 1% maximum-power threshold on 2,000 null draws per host per model and checks on 1,000 more. Matched signals use isotropic orbits, random orientation/phase, uniform e in [0,0.6], uniform period in [300,450] d and four equally likely masses. The circular search uses a 3 d grid plus 365.25 d. Recovery requires significance and a period within 5%. efficiency.csv reports paired model differences and host-bootstrap 95% ranges. This measures a search cost for this design, not the Gaia catalogue completeness. No artificial offsets were added, and the original orbit was removed before injection.
* verify.py tests sample counts, gate fractions, paired fits and injections. The exploration does not establish that any particular source is spurious.

### Data credit

ESA Gaia mission and Gaia Data Processing and Analysis Consortium (DPAC), [epoch_astrometry data model](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_astrometry/ssec_dm_epoch_astrometry.html). OpenOrbit v2.4, El-Badry et al. (2026), *OpenOrbit: four million binaries and 45 black hole candidates from Gaia DR4 astrometry*.

### Snapshot results

The pooled rank correlation is 0.027 (two-sided permutation p = 0.796). In the exploratory 345–385 d window 4/13 lie within 0.1 of the predicted diagonal. All four retain conditional orbital ΔBIC > 10 after the gate fit. Across 97 hosts the counts are 87, 83 and 83. Of the 291 local fits, 40 hit a boundary. Formal convergence there does not imply a constrained orbit.

For 116,400 injected signals, recovery is 62.56%, 56.39% and 56.15%. The annual-window figures are 59.99%, 48.61% and 48.35%. Validated null rates are 0.999%, 0.947% and 0.975%. Use fit_summary.csv, corr.csv, sensitivity.csv, offsets.csv, joint.csv and efficiency.csv for the per-model comparisons.
