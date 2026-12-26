# Testing steady-wind interaction in SN 2017hcc and SN 2015da

This five-page Letter is an author-review draft. The author list, affiliations, and contact information remain open. The code reproduces the reported comparisons from included data. The measurements refer to the matched sources and include any unresolved host.

## Build the manuscript

Run the following from the directory containing this file. The AASTeX class and vector figures are included. Use a full TeX distribution with the standard astronomy packages.

~~~sh
pdflatex -halt-on-error main.tex
pdflatex -halt-on-error main.tex
pdflatex -halt-on-error main.tex
~~~

## Reproduce the analysis offline

With the dependencies in requirements.txt installed, run the following in a fresh copy. The commands regenerate the CSVs and figures, so verify the original checksums first.

~~~sh
shasum -a 256 -c SHA256SUMS
python run.py
python verify.py
~~~

The numerical run needs no network or additional calibration data. It was checked with Python 3.12. Library and font versions can affect PDF bytes and final floating-point digits. The tests compare raw photometric transit IDs, times and uncertainties with the extracted table, check input hashes, recover synthetic line coefficients for all 39 RP transits used, and check the 1080 phase combinations. Exact recovery under the same design matrix is an algebra check. It does not establish external calibration accuracy.

## Analysis map

- common.py contains the explosion epochs, redshifts and Gaia DR4 source identifiers. The time convention follows the manuscript. Photometry is in electrons per second, with G observation times converted to an MJD-like scale by adding 55197 days.
- photometry.py produces shape.csv, anchors.csv, phases.csv and colours.csv in results/. The G and ground time series use separate, arbitrary flux scales. The quantity ratio is D and remaining is R. The low/high suffix is the added magnitude uncertainty per visit. The columns tau and power are exploratory shape-equivalent parameters. Neither enforces a physical background. The data-driven phase choices and correlated phase trials preclude an interpretation as independent significance tests.
- bounds.py computes the sampled decline limits for fixed power laws. The required_host column is the additive G rate needed to match both endpoints. A negative value is unphysical for an additive host.
- rp.py fits RP in the observed sample domain. It tabulates all fitted transits for each model, with signed amplitudes. Only the three windows in rp_windows.csv enter the comparison. Restrict rp_spectra.csv to the reference model for the nominal fit. Values of ew and continuum outside the high signal-to-noise regime are unstable and unused. In rp_windows.csv, line and G are separate medians, while q is the median of per-transit ratios. The column G is in thousands of electrons per second. The formal ranges exclude correlated and calibration errors. The host examples in dilution.csv are illustrative two-point solutions. The profile plot uses scaled samples after subtracting the full model's continuum and offset. The sensitivity table uses a two-row header.
- rvs.py produces the individual quality audit and three paired calcium template tests. Relative amplitudes are in pipeline-normalized units. The quoted error is the maximum of the propagated pixel uncertainty and three residual block estimates. It is a diagnostic scale, with no claim to a calibrated false-alarm probability. The phase range ends before the RP comparison begins.
- figures.py draws three vector figures and writes the RVS display bins. RVS fitting uses the original 0.025 nm grid. The plotted spectra use epoch weights proportional to inverse squared median error and 0.5 nm bins.

## Data and calibration

ESA/Gaia/DPAC DR4 epoch photometry, XP, and RVS VOTables are in inputs/. The exact archive queries are in sources.json and retrieval.json. The former also records the original upstream ground-data and calibration file hashes. The local ground CSVs are extracted tables from Moran et al. (2023) and Tartaglia et al. (2020), with references, systems, and limit flags. Only positive-error g, r and i detections are used. Input SHA256SUMS covers the extracted files as well.

The source matches, ground tables, and parent transit catalog follow the [SN project at the preceding GitHub update](https://github.com/phillippro/Gaia-DR4/tree/b135057d97c9f8578727a770501cca7f1cc86996/supernovae). The columns in matches.csv come from the parent target list and transit catalog. The positions use the CDS Sesame/NED lookup. Both sources have a substantial flux-excess correlation. A varying background could affect a single instrument, which motivates the independent passband tests. Time and brightness agreement support the source associations. A pre-explosion host spectrum is unavailable.

Only regeneration of the cached responses and basis coefficients needs GaiaXPy 3.0.0 and its dependencies. In that case also install the optional packages in calibration-requirements.txt. Use the ESA archive in sources.json, extract calibrations.h5, and check its SHA256 against the entry for the extracted file. The large library is omitted.

~~~sh
python response.py /path/to/calibrations.h5
python templates.py
python run.py
python verify.py
~~~

The matrices are per-transit products of the DR4 PhotPipe calibration and design matrices. The simulated basis uses a 1 nm grid from 300 through 1200 nm. The continuum basis has unit height and line templates have unit area in the scaled wavelength units. GaiaXPy's catalog correction is reversed before the coefficients are combined. The simulated Gaussian templates are fitting functions. They provide no independent kinematic information.

## Before submission

Confirm authorship and data acknowledgments. Review the matches and spectrophotometric systematics, particularly the uncertain last G anchor of SN 2017hcc. The Letter tests specific bolometric scalings under a fixed optical conversion. A physical attribution to dust or a density change would need a host-subtracted bolometric comparison with infrared echo delays included. No such attribution is claimed. Archival data and AASTeX retain the respective providers' terms and credits.
