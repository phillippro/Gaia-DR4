HD 41004 | ESA Gaia DR4 archive | 18 December 2026
https://gea.esac.esa.int/tap-server/tap/sync
gaia_source cone centre 89.95687, -48.23969 deg, radius 0.004 deg.
Other TAP files use SELECT * FROM gaiadr4.<filename without .csv> WHERE source_id IN (4794830231453653888,4794830231453653889,4794830231453653891)
Header only indicates zero returned rows. The primary has a separate environment identifier ending in 3889. Do not count it twice.
https://gea.esac.esa.int/data-server/data?RETRIEVAL_TYPE=EPOCH_ASTROMETRY&ID=4794830231453653888&RELEASE=Gaia%20DR4&FORMAT=csv

Run python fit.py here with NumPy. Equal weight per transit, median of AGIS-used AL measurements. Coefficients in order are east and north offsets (mas), parallax (mas), proper motions (mas/yr), chromatic term, optionally third scan-angle harmonics and/or east and north acceleration (mas/yr^2). Formal error diagnostics assume independent equal variance and are unsafe for inference.
Orbit trials fit four free Thiele-Innes coefficients. The eccentric trial uses e=0.74 with 180 phases. No RV phase or omega prior, no resolved binary motion model, no image deblending. Grid fractions describe period specificity only. All accepted transits are flagged blended. Apparent orbital sizes cannot be converted to companion masses.
Reference https://arxiv.org/abs/2507.10653
Data credit ESA/Gaia/DPAC. This work has made use of data from the European Space Agency mission Gaia, processed by the Gaia Data Processing and Analysis Consortium.

Student update. From the parent directory run python reproduce.py with NumPy and Matplotlib to regenerate both plots, period_scan.csv and the RVS summary.
https://gea.esac.esa.int/data-server/data?ID=Gaia+DR4+4794830231453653888&RETRIEVAL_TYPE=EPOCH_PARAMETERS_RVS_SINGLE&LINKING_PARAMETER=SOURCE_ID&FORMAT=csv
RVS rows are supplied for further analysis. No RV information entered the astrometric fit.
