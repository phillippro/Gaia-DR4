# Stellar and photocentre checks

[Two-host comparison](host_comparison.csv) · [G-band light fractions](dwarf_light.csv)

Run `python hosts.py --out results` from this directory with Python 3, requests and NumPy. Downloads are cached in `downloads/`. The script queries the [ESA archive](https://gea.esac.esa.int/archive/) using the two DR4 source IDs and cross-checks APOGEE DR17 by the star ID in the matched visits. Keep the IDs as strings or 64-bit integers, and flag fields as strings.

## Host assumptions

| Source | FLAME from XP, solar masses | FLAME from RVS, solar masses | Spectroscopic gravity check, solar masses |
|---|---|---|---|
| 3675257498632709248 | 1.677 (1.614–1.755) | 0.981 (0.959–1.026) | 1.107 |
| 1956818887114347904 | 1.306 (1.176–1.488) | 1.485 (1.386–1.567) | 1.331 |

[Gaia DR4 FLAME](https://gea.esac.esa.int/archive/documentation/GDR4/Data_analysis/chap_cu8par/sec_cu8par_apsis/ssec_cu8par_apsis_flame.html) reports model-based stellar masses and 68% intervals. The XP branch uses GSP-Phot atmospheric parameters, distance and extinction. The RVS branch uses calibrated GSP-Spec parameters, parallax and GSP-Phot extinction. Both targets have flag `0010` in both branches. Its third digit warns that the reported uncertainty deserves scrutiny. The model grid ends at the tip of the red giant branch, so evolved stars, including possible red clump stars, and blended light merit caution. The gravity check is 10^(log g − 4.438) times the square of the FLAME-Spec radius in solar units. The inputs are correlated. None of these estimates supplies an independent dynamical mass.

For 3675257498632709248, [SDSS DR17 ASPCAP](https://skyserver.sdss.org/dr17/) for 2M12435260-0831484 yields Teff 4,796 K, log g 3.03 and [M/H] −0.040. These are closer to GSP-Spec (4,868 K, 3.057, −0.071) than to GSP-Phot (4,981 K, 3.295, +0.244). Retain the tabulated flags, including the nonzero APOGEE log g field flag. The [NSS mass table](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_non--single_stars/ssec_dm_nss_masses.html) supplies an isochrone primary mass of 1.139 solar masses with mass-warning flag M. It leaves the secondary mass blank. Its limits on the secondary depend on the previous orbital interpretation. Do not combine these mass estimates as independent observations.

## Light-fraction experiment

Use a nominal extinction-corrected system magnitude from G − A_G − 10 + 5 log10(parallax − tentative_parallax_bias), with parallaxes in mas. The resulting values are 1.969 and 0.452 mag. The empirical dwarf template uses linear interpolation of the mass and absolute G columns of [Mamajek’s dwarf sequence, version 2022.04.16](https://www.pas.rochester.edu/~emamajek/EEM_dwarf_UBVIJHK_colors_Teff.txt), see also [Pecaut & Mamajek 2013](https://doi.org/10.1088/0067-0049/208/1/9). The table uses the Gaia DR2 passband. It serves as an approximate brightness scale only. A coeval secondary with mass near or above the evolving primary may have left the main sequence. The final two indicators simply check which template masses are below the two tabulated stellar mass medians.

For an assumed main-sequence secondary, beta_G = 10^(−0.4 (M_G,2 − M_G,system)). Its flux ratio relative to the primary equals beta_G / (1 − beta_G). The photocentre displacement relative to the barycentre is (beta_G − B) times the primary-to-secondary relative orbit, with B = M2/(M1 + M2). This expression can switch sign. Light in an RV spectral mask can differ from the broad-band G fraction. Both RVS tables report zero double-lined fraction and both Gaia photometric flags are NON_VARIABLE. Neither observation imposes a hard flux limit.

Credit ESA/Gaia/DPAC, SDSS/APOGEE and the dwarf-sequence authors.
