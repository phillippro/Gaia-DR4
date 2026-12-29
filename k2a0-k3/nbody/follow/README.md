# Gaia 1310908754150989824 | DR17 spectra, composite photometry and 100 kyr
Run in k2a0-k3/nbody/follow. Python 3.12, numpy 2, scipy, pandas, astropy, C++17. The four apVisit products are calibrated individual visits, not raw detector ramps. The data archive includes all four plus nine apStar template spectra. For GitHub users getfits.py retrieves the same products using the DR17 SAS and checks SHA256SUMS. The saved SkyServer tables are frozen inputs. The broadband measurements are recorded in sed.py (Gaia DR4 source photometry, 2MASS 16375183+2831560 and AllWISE J163751.89+283156.1, VizieR II/246 and II/328). W1 is partially saturated. Mamajek dwarf sequence release 2022.04.16 from https://www.pas.rochester.edu/~emamajek/EEM_dwarf_UBVIJHK_colors_Teff.txt (see Pecaut & Mamajek 2013). No XP spectrum or external mass prior is used.

    python getfits.py
    python tod.py
    python injection.py
    python moving.py > mvlog
    OPENBLAS_NUM_THREADS=1 python sed.py > sedlog
    python checksed.py
    g++ -O3 -std=c++17 long.cpp -o long
    python integrate.py 1 100000 6 > progress
    python integrate.py 0.5 100000 6 > half
    python stats.py
    python refine.py > quarter

The 42 frozen Cartesian inputs in init are the 100 yr IAS15 survivors. Each row contains mass, north, east, receding coordinate and corresponding velocities in solar masses, au and days at J2017.5. Run states.py and predict_visits.py from the parent directory only to regenerate from previous unthinned local chains. pred.csv contains component minus primary RVs (km/s), and G-band CD share. Stability columns h, n, years, flag, energy and drift are step (d), steps, duration, stop code (0 complete, 1 proximity, 2 axis, 3 solver), largest sampled fractional energy and axis errors. Suffix _1 means one day. quarter has the same columns after ID, for the five selected cases. Integrator uses separate Kepler drifts for AB, CD, outer coordinate and residual pair kicks. Thresholds are 0.005 au in drift or 50% axis change. No tides, GR, stellar evolution or lifetime inference.

TODCOR follows Zucker & Mazeh (1994) with a nonnegative fractional weight profiled over 0–0.5. Template indices refer to tpl.csv then first three rows of red.csv. Velocities in tod.csv are offsets from VREL. Ignore secondary velocity at zero fraction. A weak B-like pattern is template sensitive. No robust C detection. Blind injection uses template 8 on real spectra with template 7 for recovery. moving.py projects away a common spectrum, depth and shift (optionally curvature) before fitting two moving templates. B,C are signed line coefficients, not absolute photometry. Template mismatch, resolution and four-epoch sampling limit interpretation. Injection rows reuse noise and are not independent false-alarm tests.

The SED is an empirical ordered dwarf model (ACBD), marginalizing grey and color scatter. Unresolved data cannot label stars. Stars with mass below 0.079 are outside the SED grid. For the old mass cross-check alone these are dark and masses above 0.88 are capped. The CD fraction is sensitive to priors and does not independently validate 13%. The PDF code uses matplotlib, PyMuPDF, Noto Sans CJK and the previous ../Gaia_K3_CN.pdf as appendix. Narrative and tables describe this fixed run.
