# Finding repeat transits with Gaia DR4

[Open the lab](https://phillippro.github.io/Gaia-DR4/transit-lab/en.html) · [English guide (PDF)](Gaia_Transit_Guide_EN.pdf) · [Catalog (CSV)](Gaia_Transit_Student_Catalog.csv) · [Download the lab (ZIP)](https://phillippro.github.io/Gaia-DR4/transit-lab/download.html) · [中文说明](README.md)

**First five minutes.** Open [TOI-1895.01 at n = 10](https://phillippro.github.io/Gaia-DR4/transit-lab/en.html?signal=TIC384159646-01&n=10) and compare it with [KIC 7204722 at n = 1](https://phillippro.github.io/Gaia-DR4/transit-lab/en.html?signal=KIC7204722-01&n=1). Count the visits and the distinct orbital cycles. Copy the address to share a target and, for double transits, its cycle count. A manually entered period and a selected single-transit anchor stay in the current tab. The online lab needs no login, Python installation or Gaia token. Download and extract the ZIP for the offline version and scripts.

Student lab, 23 December 2026 data snapshot. Start with **Gaia_Transit_Guide_EN.pdf** and open **Gaia_Transit_Explorer_EN.html** locally in a browser. All plots and data in the Explorer are embedded, so you can work offline. The Chinese manual and interface are also included.

## Your assignment

Choose one TESS duotransit and one TESS or Kepler monotransit from data/first_pass.csv. For each, report which periods the Gaia observations can test and whether the fluxes support a repeat. Keep the original survey evidence separate from the Gaia evidence.

1. Record the signal key, host, Gaia DR4 identifier, reference times, duration and depth. Check whether the star has multiple signals or nearby sources. Use full IDs as strings. A Gaia source identifier can change between releases.
2. In the Explorer, look up TIC 224279805. Switch the cycle count from 1 to 10 and then 40. The 735.48630-day interval gives periods of 735.48630, 73.54863 and 18.3871575 days. The three options put usable Gaia visits in zero, one and two distinct additional orbital cycles, respectively. Check the fluxes and errors. The number of sampled windows alone cannot establish a period.
3. For one event, click a faint point and vary the number of elapsed orbits. The selected visit defined the trial, so look for independent evidence in other visits. Earlier Gaia events are valid. Allow for uncertainty in the epoch and for the point falling anywhere within the transit.
4. Check original survey data at the predicted times, including any normal-brightness measurements in the window. Confirm that each supposed absence had sufficient precision and time coverage. Consider unequal primary and secondary eclipses, eccentricity, transit timing variations, stellar variability and dilution.
5. Submit a marked G light curve, a table of all alternatives and their sampled visits, the number of independent cycles, and a paragraph on possible contaminants. Label a trial with no usable coverage as untested. A repeat can support an ephemeris while the nature of the companion remains uncertain.

## Run the code

Open a terminal in the directory containing search.py. The lab was tested with Python 3.12. Install dependencies once. Set OPENBLAS_NUM_THREADS to 1 if resource use is high.

```bash
python -m pip install -r requirements.txt
python verify.py
python search.py TIC384159646-01 --n 10
python search.py KIC7204722-01 --n 1
python search.py TIC224279805-01 --test 200 --save
python search.py TIC161686293-01 --pmin 30 --pmax 2000 --test 50
```

For TOI-1895.01, two G visits share one transit. The first two TESS events define the prediction, and the sector 100 event can test it. KIC 7204722 is an eclipsing binary with three G visits across two cycles. Use both checks before searching new signals.

The saved file TIC224279805-01_trials.csv includes all covered trials. The default run tests 42 aliases, of which 24 have coverage. Those 24 use only 14 distinct groups of visits. Read the visit_set column to identify ties. The command line prints one representative per set, up to eight. For a duotransit, --n forces one divisor and --all-aliases bypasses the original survey window filters within the specified period bounds. The Explorer also shows flagged alternatives. For a monotransit, the script evaluates each interval with constant window membership. The midpoint represents that interval and does not determine a precise period.

The box_stat field compares the inverse-variance weighted mean flux loss inside and outside the window. A larger value favors dimming. The --test option permutes blocks of fluxes and errors while keeping the timestamps fixed, then repeats the search. Visits separated by gaps exceeding one day start a new block. permuted_max_ge reports the fraction of permuted maxima at least as large as the observed maximum with a plus-one correction. This exploratory single-target diagnostic cannot establish a planet probability.

The same option injects boxes of the catalog depth into permuted data. sampled counts injections that Gaia actually sampled. top_set_above_null95 counts exact recovery of the injected visit set above the 95th percentile of permuted maxima. Different periods can produce the same visit set. These tests omit shape uncertainty, instrument correlations and a survey-wide trials correction.

## Data map

| File | How to use it |
|---|---|
| Gaia_Transit_Student_Catalog.csv | Main list of 610 signals on 605 stars, including 536 mono and 74 duo entries. The 44,576 usable G visits count each star once. |
| data/first_pass.csv | 17 initial exercises chosen using the original events, visit times and estimated noise. |
| data/all.csv | Final 840 entries on 834 stars, including 70 controls, 127 flagged for review and 33 historical exclusions. Use pool to select a group. |
| data/review_and_controls.csv | The 230 entries outside the main sample. |
| data/gaia_fov.csv.gz | All 73,124 field-of-view visits for 832 DR4 sources, including 62,117 passing the G cuts. Join on gaia_dr4, filter on keep_g and check keep_bp and keep_rp separately. |
| data/duo_windows.csv | Predicted period, divisor, nearest time offset in hours, Gaia visits and cycles per trial. Zero coverage provides no flux test. |
| data/overlaps.csv | Audit of cross-catalog matches. Never join separate signals solely because their host IDs match. |
| src/ | Original numeric extracts and supporting material, including selected raw Gaia columns in visits.csv.gz and Kepler timestamps in kep_windows/windows.npz. |

Use signal for one event sequence and gaia_dr4 to retrieve the corresponding visits. Entries with match_status equal to hold have uncertain host attribution. Eight of those have tentative IDs and two have no adopted ID. All ten are outside the search group. A value of review in match_status calls for a neighbor check even if pool is search. The dr4_orbit, dr4_eb and dr4_transit flags refer to a host catalog match. The listed signal may have a different origin.

Times t1_bjd and t2_bjd are full BJD. The processed column g_bjd_tdb is already barycentric and in TDB. Some community epochs retain their submitted BJD time scale. Verify the source before precision fitting. The epoch_note and flags columns identify model-derived times or approximate shapes. Duration is in hours. Flux loss is positive for dimming and measured in parts per thousand. Missing uncertainties are unknown.

## Selection and limitations

- G visits require a valid time, positive flux and uncertainty, at least five contributing CCDs, at most two prefiltered AF CCDs, no AF satellite event and processing flags with the lower four bits equal to zero or four. AF outlier flags remain visible because deep eclipses can trigger rejection. BP and RP use their own masks.
- Each band uses its median flux as the reference. The code adds the ESA magnitude-dependent error contribution in quadrature, then uses the larger of this error and 1.4826 times the median absolute deviation. The catalog sigma_ppt is the median of those G uncertainties. depth_over_noise uses the original survey depth, which may differ from the Gaia depth.
- For a monotransit, window_fraction measures the log-period fraction from 30 to 2,000 days that places at least one usable Gaia observation in a predicted repeat. It ignores the original survey gaps. For a duotransit, it measures the fraction of retained integer divisors with a sampled repeat. Periods start at 10 days, subject to the published lower limits and Kepler timing tests in prepare.py. These quantities describe sampling. They are not completeness estimates.
- For 26 Kepler pairs the package includes 1,402,477 timestamps from 410 long-cadence products with finite PDCSAP flux, valid time and zero SAP quality flags. A standard product was absent for 58 target-quarter combinations. The default screen sets aside periods predicting any extra Kepler event with at least 60 percent of its expected long cadences present. Check the flux before rejecting such a period. For TESS, a complete search of all later sectors is still needed.
- Within each mission and event class the ranking uses window_fraction times depth_over_noise capped at 8. The start flag prioritizes stars with a clean match, one signal, at least 30 usable G visits, RUWE below 1.4, no DR4 two-body solution, duration at most 24 hours, depth at most 18 ppt, depth-to-noise ratio at least 1.5, nonzero coverage and selected catalog checks. The practice list uses up to six per group. It makes no use of the deepest Gaia dip as a ranking criterion.
- The collection combines historical searches with different selection functions. It is unsuitable for measuring planet occurrence without additional completeness work. The original survey light curves for all targets are not bundled.

## Reproduction and attribution

Run sh run.sh in a copy of this directory to rebuild the catalogs and both offline Explorers from the snapshots, then run the checks. On systems without sh, run assemble.py, prepare.py, make_view.py, make_view_en.py and verify.py in order. These overwrite derived outputs. The PDF and optional browser tests use Playwright and Chromium. Set CHROME to a local Chromium executable if needed. README_AIP.md documents the optional Gaia refresh.

The source tags are CV9 for the supplied Chauhan et al. v9 Kepler draft, Tables 7, 8, 11 and 12, KM19 for [Kawahara & Masuda](https://doi.org/10.3847/1538-3881/ab18ab), H24 for [Hawthorn et al.](https://doi.org/10.1093/mnras/stad3783), S26 for [Salinas et al.](https://arxiv.org/abs/2610.24882v2), CTOI for [ExoFOP-TESS](https://doi.org/10.26134/ExoFOP5) and M26 for [McBee](https://doi.org/10.3847/2515-5172/aec2b9). For the 50 additional KM19 signals, shapes estimated from plots need refitting. See the individual source folders and README.md for the original selection notes.

Credit [ESA Gaia](https://gea.esac.esa.int/archive/), DPAC, [Gaia@AIP](https://gaia.aip.de/cms/services/data-delivery-service), [Bedell’s crossmatch](https://gaia-kepler.fun/), [MAST](https://archive.stsci.edu/), the NASA Exoplanet Archive and the relevant original authors. The photometric error coefficients were prepared by Saad Ahmed and Dafydd Wyn Evans for ESA/Gaia/DPAC/CU5. See README_AIP.md for calibration attribution.

## Rebuild the teaching website

Run `python build_site.py ../site` from an unmodified release to check the manifest, make the offline ZIP and stage the static files. Publish the contents of that empty-at-start output directory at the root of the `gh-pages` branch. The download page assembles the parts, checks the SHA-256 digest in the browser and offers one ZIP. After an intentional change, check the outputs and refresh SHA256SUMS before staging. The public CV9 input retains only the columns needed for these exercises. It excludes the manuscript and unused draft period summaries.
