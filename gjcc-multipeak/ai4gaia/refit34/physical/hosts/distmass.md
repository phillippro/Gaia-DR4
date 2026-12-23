# APOGEE spectral check for 3675257498632709248

The matched star 2M12435260-0831484 appears at zero-based row 382365 of the [SDSS DR17 APOGEE DistMass v1.6.1 FITS catalogue](https://dr17.sdss.org/sas/dr17/env/APOGEE_DISTMASS/). [The extracted record](distmass.csv) gives three corrected mass estimates of 1.162, 1.102 and 1.122 solar masses, with mass error column 0.116 solar masses. The models share input spectra, atmospheric parameters and abundances, including [C/Fe] = +0.046 and [N/Fe] = +0.195. Count these as one spectroscopic cross-check. They favor a host near 1.1 solar masses over the Gaia XP-based 1.68, subject to stellar evolution and training assumptions.

BITMASK = 1 indicates use in distance training. The direct APOKASC mass fields for this source are empty. Treat these as neural estimates on different training scales. This is not a direct oscillation measurement. See [Stone-Martinez et al. 2024, AJ 167, 73, Tables 2–3](https://arxiv.org/abs/2311.17887).

Use `python distmass.py` with Astropy and requests. Two SHA-256-checked byte ranges suffice to inspect the headers and the 205-row source bracket. If already downloaded, pass the original FITS file as the only argument. Its version and source row must match the hashes and identifier. Credit the SDSS/APOGEE team and DistMass authors.
