# Hipparcos intermediate astrometry for the 490 matched CLS stars

The input list contains every target with a passing identity match and at least 13 retained Gaia transits in `gold/snowline/rv_feasibility/results/targets.tsv` at [this Gaia-DR4 revision](https://github.com/phillippro/Gaia-DR4/tree/dfa87ea4d382a6dfe0c56d2bd5fdddfce44e1605). No Hipparcos acceleration or orbital detection was required. The result covers 490 of the 546 CLS dwarf targets in that study.

## Recompute the tables

Run with Python 3.11 or later, NumPy, pandas and PyArrow. The script obtains the [ESA Hipparcos 2 Java Tool 2014 data](https://www.cosmos.esa.int/web/hipparcos/hipparcos-2) if absent. It verifies the archive SHA-256 before processing. Existing `ref.parquet` and `scans.parquet` in the requested output directory will be replaced.

```sh
python data/prepare_hip.py --targets /path/to/rv_feasibility/results/targets.tsv --zip /path/to/ResRec_JavaTool_2014.zip --out rebuilt
```

The SHA-256 of the original 348,106,935-byte archive is `db850403b396ebfa493a5f457530edfac2c2fab33ad2c8795eb70c0e5a828b59`. Reference rows carry the SHA-256 of each uncompressed ESA entry.

## Reconstruction

Following the residual alignment method in [Brandt et al. (2021)](https://arxiv.org/abs/2109.06761), we minimized the weighted five-parameter residual gradient over all possible geometry deletions. Of 51,345 input rows, 26 stars required one geometry deletion each and one required two. Discarding 132 catalogued rejections with nonpositive uncertainties left 51,185 accepted scans, 35–281 per target and a median of 93. Refits for all 490 stars reproduce the five basic parameters within 0.0123 mas or mas/yr and their formal errors within 0.0058 in the corresponding units. These checks test the reconstruction only.

* `ref.parquet` contains the reference position in degrees at J1991.25, Hipparcos astrometric parameters, source identifiers, fit diagnostics and geometry edits. The `hip` and `source_id` fields are exact integers. The latter identifies Gaia DR4.
* `scans.parquet` records times `t` in Julian years from J1991.25, signed parallax factor `pf`, and scan coefficients `s,c` for east and north respectively. The field `y` is the measured along-scan abscissa relative to the Hipparcos reference direction in mas. We restored the parallax, proper motion and published acceleration terms to the residuals. The raw positive error is `sres` in mas. The error `sig` includes the star's F2-derived scale factor. The fields `row_geo` and `row_res` are the zero-based input indices of the geometry and residual data.
* For a joint model, project each Hipparcos observation onto the Gaia tangent plane, apply reference-frame calibration and perspective corrections, and subtract 26.25 yr from the Hipparcos time to use J2017.5. The Hipparcos catalogue parameters and the HGCA motions share the underlying measurements. Including them again as independent constraints would double-count information. The identifiers with stochastic Hipparcos solutions are HIP 6712, 8525, 13081, 43587 and 94645.

The optional `frame_check.py` check uses `frame.json` from [the HipDR4 calibration](https://github.com/phillippro/Gaia-DR4/blob/dfa87ea4d382a6dfe0c56d2bd5fdddfce44e1605/rv-accelerations/HipDR4/frame.json) and the repository layout above. For a different layout, run `python data/frame_check.py --inputs /path/to/rv_feasibility/inputs --hip rebuilt`. Among 374 stars selected for low HGCA acceleration (χ² below 10), extrapolated DR4 positions and Hipparcos positions differ by a median of 0.884 mas in two dimensions. The check uses shared observations and should not be interpreted as an independent measurement of the astrometric error distribution.
