# External catalogue checks for the 34 boundary cases

All Gaia IDs are decimal strings or 64-bit integers. The sample list is the existing AI4Gaia `results/refit_34.csv`. Use the commands below in this directory, with TARGETS set to that file. The checked-in tables cover all 34 IDs. The following checks concern external catalogue membership and do not constitute extra independent astrometric likelihood terms.

## ESA Gaia DR4 and Hipparcos

```sh
python nss.py "$TARGETS" work/raw work
python hipfetch.py work
python hipcheck.py "$TARGETS" work/gaia_source.csv work/hip2.csv work/hip_neighbors.csv
python hipcheck.py "$TARGETS" work/gaia_source.csv work/hip1.csv work/hip_original.csv
```

Python dependencies are requests, NumPy and Astropy. The scripts query the [ESA Gaia Archive](https://gea.esac.esa.int/archive/). `nss_counts.csv` gives per-query coverage and the SHA-256 of each original CSV response, including empty queries. Row order may change on the server. `nss.csv` retains the selected fields in archive units. Different NSS tables overlap. The 26 JerkColour rows describe changes in acceleration. They do not measure a period. Three additional targets have two-body orbits, including one poorly constrained fit. Four resolved-pair primaries warrant checks for blends or additional components. The 2 TrendSB1 entries in the non-linear spectroscopy table have slopes just 1.11 and 1.26 times their formal uncertainties. Do not add them to the likelihood when using the underlying epoch velocities.

For the [new Hipparcos reduction](https://www.cosmos.esa.int/web/hipparcos/hipparcos-2), propagate every catalogue position from J1991.25 to J2017.5 using the proper motion vector on the tangent plane. The nearest match over 34 Gaia targets is 253.96 arcseconds away. The 10-arcsecond screening radius therefore yields no matches. A reverse check is available for the nine Gaia sources with published main-table proper motions. IDs labelled nearest are unrelated stars. Skip perspective and orbital corrections at these large separations.

The original Hipparcos catalogue gives the same null result. Among 117,955 entries with proper motions the closest is 253.95 arcseconds away. Among 263 additional entries without a full solution, the nearest approximate sky position is 7,113 arcseconds away. No Hipparcos intermediate astrometry is applicable.

## OpenOrbit

```sh
python openorbit.py "$TARGETS" work/openorbit.csv
```

The [El-Badry et al. release](https://arxiv.org/abs/2612.30798) is sorted by Gaia DR4 source ID. The command verifies eleven short blocks of the public [v2.4 FITS file](https://caltech.box.com/s/m90be6hpsjypknrwswkfvw2npiqfotc3) using byte ranges or a local file with `--fits OpenOrbit_v2.4.fits`. The block file lists the zero-based first row, exclusive stop and SHA-256 for this sample only. The check fails if any target lies outside those blocks. Nonmembers are bracketed by consecutive catalogue IDs. The row index points to the match or the upper neighbour. The 6 matches all have warning bit 4 for a long-period solution with low sampled significance of the semimajor axis. Report best fits separately from the broad long-period posterior percentiles. Published OpenOrbit and NSS solutions use Gaia observations from the same release. The pilot's local reruns of OpenOrbit do not indicate published membership.

Credit ESA, Gaia, DPAC, the Hipparcos catalogues and El-Badry et al. (2026).
