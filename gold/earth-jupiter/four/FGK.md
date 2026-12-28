# Nearby Hipparcos FGK candidate counts for the forecast

Run `python3 fgk_parent.py` in this directory with Python 3.9 or later. It uses the standard library, obtains two public files (about 33 MB in total), checks SHA-256 digests and regenerates [fgk_bins.csv](fgk_bins.csv). The downloads are cached as HGCA_vEDR3.fits and hygdata_v40.csv.gz. The counts estimate how many stars could be searched. Individual Gaia DR4 epoch coverage, source matches, quality and recovery are unverified outside the test sample.

## Construction

1. The [Hipparcos–Gaia Catalog of Accelerations, EDR3 edition](https://doi.org/10.3847/1538-4365/abf93c) by Brandt (2021) has 115,346 rows in the [pinned FITS file](https://github.com/t-brandt/orvara/blob/764dae85c90c030431ebf5c722ce32e3729b28ba/HGCA_vEDR3.fits). Require unique HIP and Gaia EDR3 identifiers, a Gaia parallax of at least 10 mas and a parallax signal-to-noise ratio of at least 10. This leaves 21,067 stars. There is no threshold on acceleration, known planets, RV coverage or Gaia orbital solutions.
2. Join on HIP to David Nash's [HYG v4.0](https://github.com/astronexus/HYG-Database/tree/main/hyg) from Astronexus. There are 20,827 matched entries with apparent visual magnitude and B−V. We use the Gaia parallax throughout. For a parallax in mas, calculate distance as 1000/parallax and absolute magnitude as V + 5 log10(parallax) − 10. We ignore extinction.
3. Use 0.30 ≤ B−V < 1.40 to approximate FGK colors (18,506 stars). Keep stars within 1.0 magnitude of the [Wright main sequence, 2005 erratum, p. 7](https://arxiv.org/pdf/astro-ph/0406338#page=7). The tighter sensitivity test uses 0.6 magnitude. The cut is symmetric about the polynomial. Binaries, subgiants and some early M dwarfs may remain. This is a photometric estimate of dwarf counts.
4. For comparison to the 0.6–1.4 solar mass survey sample, also exclude stars bluer than B−V = 0.40. This approximates the dwarf mass interval using the [Pecaut & Mamajek (2013) dwarf sequence updated by Mamajek, version 2022.04.16](https://www.pas.rochester.edu/~emamajek/EEM_dwarf_UBVIJHK_colors_Teff.txt). For example, F4 V has B−V = 0.410 and 1.38 solar masses, and K9 V has B−V = 1.400 and 0.59 solar masses. Colors do not give precise individual masses. B−V = 0.58 and 0.82 are approximate boundaries for subdividing the count by color.

## Cumulative counts

| Distance | Broad FGK | Broad, tighter sequence | CLS color proxy | CLS colors, tighter sequence |
|---|---:|---:|---:|---:|
| ≤15 pc | 161 | 150 | 157 | 147 |
| ≤30 pc | 1,321 | 1,206 | 1,276 | 1,165 |
| ≤50 pc | 4,837 | 4,341 | 4,683 | 4,207 |
| ≤75 pc | 10,140 | 8,829 | 9,678 | 8,436 |
| ≤100 pc | 15,249 | 12,849 | 14,330 | 12,086 |

CSV distance intervals exclude the lower endpoint and include the upper one. Color intervals include the lower endpoint and exclude the upper one. The columns n and n_tight count stars for the 1.0 and 0.6 magnitude tolerances. The medians refer to the 1.0 magnitude tolerance. The census is magnitude selected and strongly underrepresents late K dwarfs at larger distances. It can contain some of the original CLS stars, so do not add 490 to the cumulative totals. A specific DR4 study must rematch across releases, check binary contamination, establish a survey selection function and measure detection probabilities at the new schedules and brightnesses.

HYG v4.0 is distributed under [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/). We credit David Nash / Astronexus and release the adapted binned counts under the same terms. Changes include matching by HIP, recalculating distance and absolute magnitude, applying the cuts above and aggregating rows into color and distance intervals. No original catalog is included.
