# Continue the Gaia DR4 interstellar-object search

From the Gaia-DR4 repository root, enter `interstellar-objects/` and work from this folder. The baseline data and original report are included, so the first step works locally without re-downloading survey data. A GitHub connection is optional.

## Resume after phase 2

Read [the new report](phase2/Gaia_DR4_ISO_CN.pdf), [review log](phase2/STATUS.md), [per-visit table](phase2/results/Gaia_ISO_8_sources.csv) and [offline replay instructions](phase2/README.md). The baseline checks work independently of the new analysis. The full second stage adds PyMuPDF to the pinned baseline packages.

> Read AGENTS.md and phase2/STATUS.md. Start from transit 66409161580277857 of -4172920543. Preserve measurement IDs, model the across-scan uncertainty and competing field sources, propagate an ensemble to archival exposures and test any associations on held-out measurements. Use -4165652495 to investigate a blend with a bright neighbour. Save new experiments separately and report remaining coverage gaps.

## Completed review and original selection

The primary question is whether a significant along-scan slope survives a robust refit within a transit and whether it is consistent with the proposed link to the other transit. Check all eight rows in `phase2/inputs/priority.csv`, including transits missing from the list of usable slopes.

1. Reconstruct every transit from `baseline/data/linked.csv` and `baseline/data/ccd.parquet`. Join with integer transit IDs, inspect flags, retain the independently counted photometry in `baseline/data/transits.csv` and record where only a preliminary position exists.
2. Reproduce the stored AL slopes and errors from `baseline/src/motion.py` with a new implementation under `phase2/`. Audit the projection and the covariance. Repeat after dropping each CCD when possible, changing the error floor and accounting for common offsets within a transit. Mark very short or sparse fits as fragile. Compare the inferred AL velocity with the projected inter-transit prediction and include its uncertainty. A constant angular velocity is only an approximation.
3. Compare stationary positions at each epoch, a single moving source, and mixed or mismatched transits. Document priors, outlier treatment and degeneracies. Use available comparison data to test the diagnostics. Check what background evidence actually exists for each source. The 40 previously reviewed alerts have much better background coverage than most of the unresolved sample. Leave a case open if the necessary field data are missing.
4. Deliver a CSV with signed source and transit IDs, a diagnostic plot for each source, tests on synthetic stationary and moving tracks, and a short report. Record which records could be relinked, have evidence for an incorrect association, or remain inconclusive. Do not interpret failure of one short-arc fit as evidence of interstellar origin.

Example from the archived slopes for source -4165652495, in mas/s. One transit has +4.366 ± 0.124, the other −0.006 ± 0.382. The original association predicts about +5.98 in both. Check whether the discrepancy is stable to measurement and model choices.

## How to run the checks

From the extracted project root, `python3 start.py` needs only Python 3.9 or newer. It restores the two split files from the local snapshot-parts directory, verifies the original baseline manifest and checks the input lists. `python3 start.py --rebuild-inputs` regenerates those lists from the archived CSVs.

For scientific analysis, the tested environment uses Linux x86-64, CPython 3.12, g++ with C++17 and the Python versions in `baseline/requirements.txt`. A compatible existing environment is sufficient. To set up a fresh virtual environment if needed, run the commands below. Package installation needs a working package source.

```bash
python3.12 -m venv .venv
.venv/bin/python -m pip install -r baseline/requirements.txt
.venv/bin/python start.py --fit
```

The optional test compiles the C++ model in a temporary directory and checks four saved fits. The full historical pipeline additionally uses zlib headers, Pango and CJK fonts. It writes to its working copy and is unnecessary for the first review. On Windows, use a Linux environment such as WSL for the native fit code. The package includes all baseline data locally. The repository stores all inputs, with the two largest files split for transfer. Restored copies are ignored by Git. Include the whole project directory in a sparse checkout.

## Working lists and original evidence

- `phase2/inputs/unresolved.csv` contains 1,043 poor fits and 365 underconstrained tracks. The sorting uses the maximum absolute nominal AL slope significance over transits with at least three good CCDs, a span of at least nine seconds and transit flag 1.
- A contains 8 sources above 5. B contains 15 more above 3 and up to 5. C contains 819 with a usable slope at or below 3. D contains 566 without a qualifying slope. These review thresholds are exploratory. Multiple testing, correlated errors and incorrect links can all affect the ranking.
- `phase2/inputs/priority_transits.csv` contains the 15 usable slopes of group A. The full candidate memberships, including low-quality measurements, are in the baseline data.
- `baseline/results/screening.csv` covers all 1,957 sources. `alerts_review.csv` and `background_review.csv` record the 40 earlier alerts and the 104 reviewed positions. `ground_test.csv` and `joint.csv` contain trial links and joint solutions. All are under baseline/results.
- `baseline/results/coverage.csv` and `actual_scan.csv` distinguish commanded scanning from local empirical timing. The 1I and 2I investigation found no convincing precovery. The coverage is incomplete.
- `baseline/Gaia_DR4_ISO_CN.pdf` and `baseline/README.md` describe the original analysis in Chinese. The PDF, source code, tables and observational excerpts have been preserved.

Following the eight-source review, apply validated diagnostics to group B and investigate additional Gaia field visits and ground observations for promising individual transits. Before inferring an ISO density or discovery rate, calibrate the full selection function through injection and recovery.
