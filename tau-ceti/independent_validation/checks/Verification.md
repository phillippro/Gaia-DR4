# Validation record

25 December 2026 UTC. These checks were run in the research workspace and in a separate reconstruction folder. The tests establish numerical reproducibility on this machine. They do not certify the astrophysical model.

## What was rebuilt

- The second folder initially contained the code, pinned input snapshots and public archive packets. It lacked the derived per-ID epoch files, new prediction tables and figures. The reconstruction ran the baseline, target and colour phases in order using `python3 reproduce.py --phase baseline --phase target --phase cohorts --exofit`.
- The two magnitude studies were replayed as `python3 cap_test.py --boundary` and `python3 cap_test.py --cap`. These are the two branches of the normal brightness phase. Each uses the predeclared selection and re-creates its own per-source tables.
- The public RV check, RV-host ephemerides, mission-window projection, comparison tables, companion refits and viewer were separately rerun as listed in [reproduce.py](../reproduce.py). All 105 files in [output](../output) were identical by byte comparison. The original and replayed viewer HTML and 17 vector figure PDFs also matched. PDF creation times were suppressed for vector figures. The article PDF itself includes typesetting metadata.
- The direct ExoFit run used the original archive with SHA-256 `854e662db9980a24866b088b4d46e1d8f49315ea444a0591ee418af5cba57fc7`. Its independent AL fits agree with the analytical implementation to within 0.000003 µas. ExoFit is optional for consumers who only want to check the saved tracks and rerun the numerical study.
- [verify.py](../verify.py) passed in both copies. It checks the planning hashes, 28 packet digests, 203 decoded source tables, candidate disjointness, all 20,242 visits, the two CCD reductions, both modes of the correction tool, whole-star omissions, 168 subgroup comparisons, all 40,000 paired target draws in the released visit-model file, orbital controls, Lick bounds and 2,272 periodograms. The simulation draws are paired by scenario and should not be counted as independent observations.
- [browser.js](browser.js) exercised the initial target view, filters, no-match state, both reductions, both correction modes, every source trace and three tab-separated exports. The test uses a simulated DOM in Node. No graphical browser preview was available. The PDF pages were rendered separately for visual review.
- The manuscript has 22 pages, 17 figures and 11 tables. Pages 9–16 cover the planet controls, target fits, parallax, conditional simulations, velocities and the long baseline. Pages 17–21 cover the limits of transfer, RV hosts and sensitivity to the training sample.

## Running the checks

Run from the directory containing [README.md](../README.md).

```sh
python3 verify.py --archive
node checks/browser.js
python3 reproduce.py --paper
python3 verify.py
```

For a fast integrity check of generated tables, `python3 verify.py --quick` skips decoding the epoch packets but still checks packet hashes. Use `python3 verify.py --archive` on an unmodified copy. The archive manifest includes readings, code and generated products. Different Python, BLAS, font and TeX environments can produce small numerical or binary differences after a rebuild.

## Environment and limits

The tested system used macOS, Python 3.9.0, NumPy 1.24.4, SciPy 1.8.0, pandas 2.3.3, Matplotlib 3.5.1, PyMuPDF 1.26.4 for PDF review, TeX Live 2018 and Node 23.11.0. The driver sets numerical library thread counts to one. The offline path does not require PyArrow. Full re-extraction of the Chinese mirror or the earlier stellar catalogues is separate from replaying the supplied inputs.

Catalogue flags may be incomplete. Injections use observed backgrounds. Relative gains test the stated sampling and reduction, and neither a suppression contrast nor the peak-count criterion establishes that any individual signal is spurious. The archived multi-instrument RV results and earlier 10,000-trial search are checked from summaries. Their complete original inputs are outside this release.

