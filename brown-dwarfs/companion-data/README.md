# External observations for the Gaia brown dwarf survey

Open the [offline report and target explorer](REPORT.html) in a browser. The diagrams, target finder, selected time series and methods are embedded. Search a component and use the download buttons to export its velocities, positions or mass constraints. The [combined table](results/mass_limits.csv) covers nine targets and keeps all model and confidence flags. Keep the adjacent files to follow links to tables and full-size diagrams. The [written report](REPORT.md) and [methods](METHODS.md) contain the same science.

The analysis finds **no secure new satellite**. It tests the origin of selected astrometric signals and measures sensitivity to hypothetical companions. The 132 directions cover 113 systems. The eight supplements include ε Indi, Luhman 16, CD−35 2722 and HD 206893. A further source in the J0844 field is treated as an alternate reference. The [programme list](results/targets.csv) and [expanded list](results/targets_plus.csv) link each object to the strongest available test. Read every Gaia identifier as text.

## What the data can decide

| Question | Starting points |
|---|---|
| What data exist for a component and its reference? | [All 234 IDs](results/components.csv), [pointing groups](results/pointings.csv), [Gaia RV quality](results/gaia_rv.csv), [published velocities](results/rv_literature.csv) |
| Which measurements can I use? | [56 companion velocity records](results/companion_rvs.csv), [342 imaging records](results/imaging_positions.csv), [924 stellar nightly records](results/primary_rvs.csv), [2,469 Gaia transit velocities](results/gaia_transits.csv) and [column definitions](METHODS.md) |
| Are there independent infrared positions of both objects? | [NEOWISE quality](results/wise_quality.csv), [same-frame pairs](results/wise_pairs.csv), [grouped positions](results/wise_epochs.csv) and [predicted motion](results/wise_orbits.csv) |
| Is a reference star responsible? | [Stellar series](results/stellar_series.csv), [fixed stellar tests](results/stellar_screen.csv), [J0844 alternate reference](results/j0844_astro.csv), [Gaia attribution](results/attribution_survey.csv) |
| Does the proposed motion on B predict the observed RVs? | [2M1510](results/rv1510_fixed.csv), [GJ 1048](results/projected_checks.csv), [SIPS](results/sips_test.csv), [Königstuhl 1](results/koe_fixed.csv) |
| What do the RVs constrain if phase is unknown? | [Circular RV bounds](results/rv_phase_limits.csv), [eccentric cases](results/rv_ecc_limits.csv), [varying period](results/rv_phase_bands.csv) and [exposure times](results/rv_windows.csv) |
| Which mass bounds allow every inclination? | [Physical astrometry and RV fits](results/joint_limits.csv), [eccentric orbits](results/joint_phase_grid.csv), [upper and lower bounds](results/joint_certificates.csv) |
| Do other images support the proposed orbit? | [AL 189 B held-out images](results/al_ir_holdout.csv), [conditional mass](results/al_posterior.csv), [G 196−3 contrast](results/g196_ao.csv), [ground-based measurements](results/ground_epochs.csv) |
| Does including ε Indi A change the result for Ba or Bb? | [Imaging residuals](results/indi_holdout.csv), [three-source fit](results/india_binary.csv), [period tests](results/india_scan.csv), [Ba and Bb simulations](results/indi_10_180_added_recovery.csv), [fixed-period mass bounds](results/indi_bounds.csv) |
| Which additional ε Indi data constrain short periods? | [NACO dates](results/indi_naco_log.csv), [new NACO images](results/indi_extra.csv), [FORS2 measurements](results/fors_epochs.csv), [final period searches](results/fors_search.csv), [mass bounds](results/fors_bounds.csv) and [eccentric sensitivity](results/indi_ellipses.csv) |
| Do the ε Indi periods agree across instruments? | [Separate searches](results/indi_split_search.csv), [predictions](results/indi_split_transfer.csv), [joint tests](results/indi_split_agreement.csv), [sensitivity to noise and orbit assumptions](results/indi_final_bounds.csv) and [recovery tests](results/indi_final_recovery.csv) |
| Does the 72-day peak in SCR J1845−6357 B survive? | [New imaging](results/scr_epochs.csv), [joint models](results/scr_binary.csv), [visit checks](results/scr_influence.csv), [repeated searches](results/scr_repeat.csv) and [stellar velocities](results/scr_primary.csv) |
| What does Luhman 16 constrain? | [214.48-day test](results/luhman_edge.csv), [Luhman 16 nights](results/lcr_nights.csv), [orbital evidence](results/lcr_evidence.csv), [fast search](results/lcr_fast.csv), [orientation tests](results/lcr_limits.csv) |
| Which measurements would help next? | [AL 189 observing windows](results/al_visibility.csv), [predicted date pairs](results/al_dates.csv), [cadence simulations](results/al_cadence.csv), [2M1510 and GJ 1048 simulations](results/rv_power.csv) |

## What runs from Git

The checkout contains the 348 result files, 15 figures, source code, request records, the 29 archive tables used for the local checks and the compact image and calibration data needed for the ε Indi astrometric analysis. [Independent ε Indi checks](https://github.com/phillippro/Gaia-DR4/blob/main/brown-dwarfs/epsilon-indi-checks/README.md) cover calendar-year omissions, a separate NACO fit and blind recovery. [The earlier survey](https://github.com/phillippro/Gaia-DR4/blob/main/brown-dwarfs/moons/README.md) describes the parent sample. Each directory has its own entry point.

Use the [recorded environment](environment.json) and [package versions](requirements.txt) for numerical comparisons. The reference run used CPython 3.9 on macOS. From this directory, verify a pristine copy before regenerating products.

```sh
python3 -m pip install -r requirements.txt
python3 verify.py --hash
node test_report.cjs
```

Node.js is optional. The Python checks run offline after installation. They cover the measured time series, component and visit counts, sky-to-velocity projection, orbital fits, fixed predictions, detection thresholds and mass limits. They also validate all 3,501 request records and the archived subset. Use `./run.sh --quick` to repeat the checks without requiring unchanged file hashes.

### Refit ε Indi offline

Run the [ε Indi replay](replay_indi.py) in a new directory. The program copies code and inputs only. It begins with detector windows, extracted fluxes, the published NACO positions and Gaia measurements. It then remeasures the relative positions, fits the wide binary, tests short periods on both components and compares the regenerated result tables with the reference files. The period scans and simulations are computationally intensive.

```sh
python3 replay_indi.py scratch/indi
python3 replay_indi.py --compare scratch/indi
```

Add `--strict` for byte equality. Otherwise the comparison requires unchanged identifiers, order, headers and labels and accepts numeric differences up to 10⁻⁹ absolute or relative. Each step writes a log to `scratch/indi/scratch/replay/`. The two early CRIRES spectroscopy products `indi_jband.csv` and `indi_old_calibration.csv` have their own inputs and are outside this astrometric replay.

The J-band calculation uses [optical depths](input/indi_atmosphere.npz) derived from the Y and J dry and wet SkyCalc responses, restricted to the wavelength interval used by the filter. The four full FITS responses can be used to rebuild the coefficients with `python3 indi_colour.py --prepare-atmosphere`. The [source table](archive.csv) gives the paths and checksums. Use [these instructions](https://github.com/phillippro/Gaia-DR4/blob/main/brown-dwarfs/epsilon-indi-checks/REPRODUCE.md) to repeat the additional independent checks and recoveries.

### Larger archive and optional full replay

The full multi-target analysis also needs the original spectra, detector extracts and archive responses. Those bulk files are excluded from Git. [The previous replay record](replay_check.json) describes a run from that full snapshot. The 119 steps include analyses outside the ε Indi replay.

`python3 download.py` reports the acquisition inventory without making a request. [queries.jsonl](queries.jsonl) stores 3,491 JSON requests, one per line. The ten remaining SkyCalc recipes are in `input/`. Run `python3 download.py --unpack-queries` to restore individual recipe files without replacing existing content. Use `--fetch` together with `--keys` to request specific missing files. Only responses matching the original hashes are accepted. Getting the responses alone does not regenerate every detector extract.

Use the following commands **only with the complete archive and its original inputs** in a new working copy. Allow several GB of scratch space.

```sh
python3 download.py --check
python3 verify.py --full-archive
python3 compare_replay.py --prepare scratch/replica
(cd scratch/replica && ./run.sh)
python3 compare_replay.py scratch/replica
```

The destination must be new. Running `./run.sh` directly updates the working copy. Use `./run.sh --list` for stage names. For comparisons after rerunning code on another system use `python3 verify.py --science-only` and inspect any differences before interpreting them.

### Original acquisition and parent reductions

The 1,571 responses labelled `frozen` occupy 610.24 MiB before compression. The 1,639 `optional` records cover 7,203.85 MiB of additional products used during preparation and checks. Their retrieval paths are under `scratch/` and the temporary copies can be absent. Use `python3 download.py --state optional --fetch` only if rebuilding those earlier reductions. This is a multi-GB retrieval. The 291 `unused` records cover alternatives with no stored file, including failed requests. Use `--inventory` only in the complete acquisition workspace. It requires the original file bytes.

The optional scripts `inventory.py`, `snapshot.py` and `indi_input.py` refer to the original neighbouring projects. Image and spectral preparation routines include `prepare_imaging.py`, `ground_input.py`, `model_input.py`, `plate.py`, `gcr_extract.py`, `sips_extract.py` and `lcr_extract.py`. Additional detector extraction paths are available in `ao196.py`, `cr_pairs.py`, `slitcheck.py` and `j0219.py`. Those steps have separate data requirements. They precede the replay boundary. Existing reduced inputs suffice for all reported fits and figures.

For ε Indi the compact replay includes extracted NACO and FORS2 windows and the G140H colour data. For the optional preparation from raw exposures, start in a working copy with the catalogue tables and the needed original products. The first step below also needs the NIRSpec cube and the original image measurements. Dates in the input log are from [Chen et al.](https://arxiv.org/pdf/2205.08077#page=4).

```sh
python3 indi_colour.py --prepare
python3 indi_detector.py --final
python3 fors_input.py
python3 fors_stamps.py --final
./run.sh timing naco fors external separate sensitivity joint_limits benchmark report
```

For SCR J1845−6357, the optional extraction starts from the ESO products listed in [archive.csv](archive.csv). The following commands rebuild compact images, historical checks, detector profiles and spectral templates. Run them only in a working copy with the original products present. The offline replay already includes these inputs.

```sh
python3 scr_images.py --final
python3 scr_history.py --prepare
python3 scr_slits.py --extract
python3 scr_extract.py --prepare
python3 scr_velocity.py --prepare
```

The parent visit selection and model snapshots can be regenerated separately with `python3 scr_input.py --parent` in the original workspace. Keep Gaia transit IDs as strings. The [fixed-period envelopes](results/indi_bounds.csv) and [sampled search probabilities](results/scr_repeat.csv) answer different questions. See [Methods](METHODS.md) before using either for population statistics.
