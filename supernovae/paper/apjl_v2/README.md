# ASASSN-15lh • ApJL working draft, revision 2

This author-review package contains an AASTeX 7.0.2 Letter, three vector figures, two tables, and the data behind them. It covers ASASSN-15lh alone. The measurements of SN 2017hcc and SN 2015da belong to a separate study.

## Typeset the manuscript

Use an up-to-date TeX Live installation with pdfLaTeX and microtype. The AAS class is included unchanged under the LPPL as stated in its header. The editable bibliography in references.tex is read directly by main.tex. No BibTeX run or external figure downloads are needed.

~~~sh
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error main.tex
~~~

## Check the evidence and rebuild the figures

The following commands work in an extracted copy. The analysis uses Python 3.12 with the versions recorded in requirements.txt. A TeX-only reader can skip this step.

~~~sh
python -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python check.py
.venv/bin/python compare.py
.venv/bin/python figures.py
~~~

The check starts from the projected detector response and host-subtracted samples. It solves the six-bin generalized least-squares problem for the early, post-peak and control visits, checks the full covariance and the temperature profiles, and computes synthetic photometry. It verifies the individual CCD rates against the transit average. It refits both free-index light-curve shapes to the joint data and to the two V-only variants. It regenerates data/synthetic.csv and data/timing_tests.csv. Figures use the archived profiles and measured spectra. Recompile the manuscript after changing a figure.

The package includes the outputs of the host fits and simulations. It omits the large ESA PhotPipe library and the original archive downloads. For a new reduction the retrieval URLs and checksums are in data/sources.json. The checksum for calibrations.h5 applies to the extracted file. The parent supernovae project contains the raw-input pipeline and the optional local export.py utility that prepares this data snapshot.

## What the comparison establishes

The four temporal fits share the same G and V observations, common baseline term and censored likelihood. At fixed initial exponent two, allowing the rise to flatten lowers the deviance by 15.52. The two free-index functions differ by just 1.98 with unrestricted onset. The preferred form depends on the relationship between launch and first light. These are differences in fit quality for rise functions. Neither function is a unique signature of a tidal disruption or supernova.

The comparison code starts from the projected XP samples and measured fluxes. It evaluates the joint temperature and normalization region within 5.99 of the minimum chi square, retains points below a specified luminosity ceiling, and minimizes the blackbody radius. At each temperature the minimum allowed amplitude determines the minimum radius and luminosity. The nominal ceiling of 2.4 × 10⁴⁵ erg/s allows the upper quoted peak luminosity in Dong et al. It assumes no brighter early flash. A freely expanding compact source at the reference speed can reach the inferred radius only after at least 3.27 observer-frame days. This necessary condition uses a benchmark speed of 36,000 km/s motivated by Chatzopoulos et al., Table 1. The time and flux constraints share the same transit, so they enter separately. No joint probability is assigned to the spectral tolerance and the time cutoff.

The model comparison table also records alternative velocity and luminosity ceilings, a larger sky uncertainty, a floating peak within five days of the reference maximum, and a Gaussian 0.35 mag pre-peak G offset. The two fixed temperatures simply extrapolate Dong et al. in kelvin to May 2. For clarity, the published temperature dispersions and the external host evidence are outside the numerical model comparison. The discussion weighs the external evidence separately. No fully specified hydrodynamic or disruption model is fitted.

## Data guide

| Files in data/ | Meaning |
| --- | --- |
| g_epoch.csv, early_ccd.csv, early_flags.json | DR4 transits through MJD 57210, individual astrometric CCDs on May 2 and quality bits. Times have the archive offset of 55197 days added. An empty AF9 row means no measurement. Rates are electrons per second. Keep the identifiers as integers or strings. |
| early_host.csv, early_data.csv | Baseline and fitting data. G is excess rate divided by 2500. V is flux relative to magnitude 17. The V rows encode the 17 ASAS-SN entries from Dong et al. Table S4. The error field is empty for limits. |
| early_fits.csv, onset_profile.csv, timing_tests.csv | Rise fits, relative profile deviances and within-sample checks. All temporal fits use observer-frame days. The curved case rounds the approach to maximum. The stack test uses uniform weights over MJD 57146 to 57154, with the right endpoint excluded. |
| xp_pixels.csv, samples.npz | Ordered BP and RP difference samples and covariance per epoch. The design matrix predicts a sample rate per unit of 10⁻¹⁹ W m⁻² nm⁻¹. The Planck templates use that same unit at observed 550 nm before foreground attenuation. The array temperatures is in kelvin. |
| xp_bins.csv, xp_bin_covariance.npz | Six observed flux densities in W m⁻² nm⁻¹ and their covariance in squared units. The bin edges define the model. The outer bins have little sensitivity at the extreme wavelengths. |
| filter_projection.csv, synthetic.csv | Projections of the basis spectra onto GaiaXPy 3.0.0 DR4 GaiaGaia G and unstandardized Jkc V and the resulting magnitudes. Use each filter's own zero point. The G transit photometry has its own zero point of 25.623715. |
| xp_fits.csv, xp_profile.csv, xp_continuum.csv | Fits, relative chi squares and reddened observer-frame continua. Empty temperature endpoints indicate that the profile extends to the grid edge. |
| xp_sensitivity.csv, xp_colour_test.csv | Changes under different background, catalog correction and relative BP/RP normalization assumptions. |
| host_validation.csv, host_sensitivity.csv | Out-of-sample host tests and the effects of truncation, background variance, and each template omission on the May 2 result. The contrast column is in 10⁻¹⁸ W m⁻² nm⁻¹. |
| model_comparison.csv | Temporal fits in Table 2 and sensitivity tests. The unrestricted case underlies the first three numerical columns. The speed_36000 case supplies the final column. The rows with speed_profile_color allow peak date and color offset to vary together. Ages are observer-frame days. |
| photosphere.csv, radius_limits.csv | Profiled amplitudes and blackbody radii at each temperature and their extrema within the XP tolerance. Flux is in W m⁻² nm⁻¹, luminosity in erg/s, and radius in cm. An infinite luminosity cap gives a grid-dependent minimum. |
| color_models.csv | Fixed-temperature fits to one epoch with a common or separate BP and RP normalizations. |
| injections.csv | Gaussian recovery simulations with seed 20261226. These measure internal performance under the adopted noise model. |

The early, post and control epoch identifiers are 30470500153837139, 33718580176752800 and 28481475042481476. The synthetic V point replaces the G series in the two alternative fits. These are sensitivity tests using the same transit.

## Author review before submission

- Replace the temporary byline with the agreed authors, affiliations, ORCIDs and email addresses. Add funding and contributor statements as appropriate. Review the AI-use disclosure against the actual workflow and the [AAS author guidance](https://journals.aas.org/author-llm-guidelines/).
- Check the source association, scan-dependent host contamination, the BP/RP calibration and the applicability of stellar passband transformations to this transient. In particular, inspect the negative control and the discrepancy between the post-maximum temperature estimates. The quoted errors are conditional. The early point does not resolve a separate precursor.
- Obtain individual ASAS-SN exposure times, weights and passband information if stronger timing or color constraints are needed. The 5.15-day lead refers to the tabulated stack epoch. Examine the assumed luminosity and expansion speed ceilings before adopting any onset constraint. The two analyses that replace G with synthetic V cannot validate the absolute calibration independently.
- Verify preferred DR4 references at submission, deposit the reviewed files in a suitable repository and update the data statement with persistent links. No journal submission or public data deposit is implied by this draft.

Data credits go to ESA/Gaia/DPAC, ESA/Gaia/DPAC/CU5 for the DR4 PhotPipe calibration file, and Dong et al. (2016) for the ground-based series. See the references in the manuscript, the [Gaia conditions of use](https://www.cosmos.esa.int/web/gaia-users/license) and the [GaiaXPy version record](https://doi.org/10.5281/zenodo.24749625).
