# LTT 1445 | 2026-12-19

The updated PDF contains a new eight-page analysis and the earlier twelve-page archive study. Use the new section for LTT 1445.
All fits are exploratory. Posterior quantiles describe local branches and are not marginalized over unidentified orbital modes. No radial velocities were fitted.

## Data and image replay
manifest.csv lists 22 original products at MAST and their original SHA-256 hashes. replay/ contains the 13 original HST files and three reduced JWST F115W files for measurement only. The JWST files retain the primary header, SCI and DQ on the original pixel grid, zero outside x < 850 and y >= 1450 (zero-based), no other extensions. Never use the zeroed pixels for inference. These are not archive originals. sparse.py generates these copies if all originals are available. The saved PSF coordinates were obtained from original files. Offline replay reproduced frames.csv byte for byte. Run from replay/ with python psf.py and compare to ../frames.csv. Coordinates in pixels are zero based. JWST A is a rounded template anchor, B and C are fitted relative to that anchor. BA and CA offsets are east and north in mas. Per-frame alternate mask shifts >=4 mas are rejected. epochs.csv contains the six group medians. Source CSVs named by 19-digit identifiers are Gaia DR4 EPOCH_ASTROMETRY data in DATAMODEL_STANDARD CSV format. The naming A, B, C follows the order in prep.py. A.txt B.txt C.txt have dt (yr from J2017.5), sinPA, cosPA, AL parallax factor, AL after reference motion removal (mas), formal error, CCD count.

## Recompute
Use Python 3.12 with numpy, scipy, pandas, astropy, matplotlib, emcee and g++. Set OPENBLAS_NUM_THREADS=1. From this directory run
```
python prep.py
g++ -O3 -ffast-math -shared -fPIC body.cpp -o body.so
python fit.py main
for name in mainP exP blindP wideP nojP exlooseP; do python launch.py "$name" 41 1 > "$name.log"; done
for name in mainN exN blindN; do python launch.py "$name" 41 -1 > "$name.log"; done
python summary.py mainP
python modes.py mainP
python scan.py mainP
```
Copy the archive before re-running to preserve chains. Launch seeds for the first six production ensembles were randomized. The included nine chains reproduce the supplied posterior.csv using summary.py. Monte Carlo repeats will differ. figs.py mainP expects FITS in the working directory (link the replay files). The closed-form nuisance solution uses a fixed parallax scale for the dynamics plus an AL parallax correction. The representative orbit in scan.py has the regularizing velocity term described in the report. The linear residual experiment does not establish planet exclusion or a Bayes factor.

## Output conventions
Each chain is saved every 6 steps with axes time, walker, state. Discard first 200 saved steps. Columns are M_A, M_B, M_C in solar units, B-A and C-A east and north positions in mas, corresponding 4 relative velocities in mas/yr, z_BA, vz_BA, z_CB, vz_CB in au and au/yr. Extended runs append east and north acceleration of A in mas/yr^2. P/N label the initial relative line-of-sight velocity branches. The numerical inclination convention uses the angular momentum in the east, north, model-z basis. No ascending node is determined. The outer pericenter cut is a heuristic. Blind runs project out quadratic and cubic terms for A. Posterior percentiles are 2.5,16,50,84,95,97.5. Modeslog is a multistart stress test with and without early B/C swaps. residuals.txt corresponds to the representative trajectory in scan.py. Injection fractions measure conditional template detections near the injected period, not correct orbit recovery.
