# Gaia DR4 epoch photometry via Gaia@AIP

Use [Gaia@AIP Data Delivery](https://gaia.aip.de/cms/services/data-delivery-service) when ESA DataLink is busy. The TAP query selects source identifiers from gaiadr4.gaia_source. A separate UWS job takes the resulting TAP job ID and returns epoch_photometry. The anonymous route worked in this test. For an authenticated session, set AIP_TOKEN in your own environment. Keep tokens out of files submitted for class.

1. Install requests, astropy and numpy for Python 3.
2. Save one decimal DR4 source ID per line. Preserve the digits as text or signed 64-bit integers. Use up to 1000 IDs per request.
3. Run `python download_aip.py aip_ids.txt trial` to fetch all sources in this list. For one source substitute `example_ids.txt`. The last argument labels the output. Use a new label for a different list.
4. A timeout can be resumed by running the same command in the same working directory with the same label. Two small local URL files record the remote TAP and UWS jobs.
5. Run `python verify_aip.py aip_ids.txt trial_result.dat` to check identifiers and row counts, replacing aip_ids.txt with the input used. The result is an unchanged VOTable. A count of finite measurements with positive uncertainties is only an inventory check. Flagged visits require separate scientific vetting.

Read the [Gaia DR4 epoch photometry documentation](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_photometry/ssec_dm_epoch_photometry.html) before analysis. Convert the already barycentric time coordinate to match published transit epochs. No additional light travel time correction should be applied.

```python
from astropy.table import Table
from astropy.time import Time
import numpy as np
t = Table.read("trial_result.dat", format="votable")
keep = np.isfinite(t["g_obs_time"]).filled(False)
bjd_tdb = Time(2455197.5, np.asarray(t["g_obs_time"][keep]), format="jd", scale="tcb").tdb.jd
```

BP and RP each have their own time column. Review the [known issues](https://www.cosmos.esa.int/web/gaia/dr4-known-issues#ErrorsEpochPhotometry), estimate scatter from comparison visits, and examine flags and neighboring sources before interpreting a low-flux point.

Credit the ESA Gaia mission, the Gaia Data Processing and Analysis Consortium (DPAC) and Gaia@AIP as described in the [data centre documentation](https://gaia.aip.de/metadata/gaiadr4/epoch_photometry/).

## DR4 flux uncertainties

The auxiliary file `coefficients.zip` comes from [Gaia DR4 coefficients for photometric error renormalisation](https://www.cosmos.esa.int/web/gaia/dr4-coefficients-for-photometric-error-renormalization). It can be downloaded again using `python get_coeff.py`. Keep the file alongside `dr4_errors.py`. Follow the DR4 instructions for field-of-view fluxes by interpolating the additional error against the corresponding band magnitude, holding the end values constant outside the tabulated range and adding in quadrature. Apply this once to raw epoch flux errors. The helper ignores invalid uncertainties and leaves inputs unchanged.

```python
from dr4_errors import renorm
for band in ("g", "bp", "rp"):
    t[f"{band}_error_renorm"] = renorm(t[f"{band}_mag"], t[f"{band}_flux_error"], band)
```

This product makes use of public data provided by ESA/Gaia/DPAC/CU5 and prepared by Saad Ahmed and Dafydd Wyn Evans. Cite D. W. Evans et al., “Gaia Data Release 4: Photometric calibrations and catalogue” when using these calibration data.
