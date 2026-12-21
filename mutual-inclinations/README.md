# Gaia DR4 mutual inclinations

Does the mass of the innermost transiting planet predict alignment with a distant giant after accounting for period and observed multiplicity?

[Read the four-page research plan](Gaia_DR4_Mutual_Inclinations.pdf)

## Reproduce the planning calculations

Run from the repository root with Python 3.10+ in a virtual environment.

```sh
python -m pip install -r requirements.txt
python -m unittest -v
python inclination.py
python report.py
```

The last command regenerates the PDF in place. The literature estimates on page 1 are transcribed summaries. Page 4 uses a one-sided F test at 5% size for independent Gaussian projected offsets with known zero means. For 18° versus 7° and 5° common uncertainty, 80% power requires 12 systems per group under these assumptions. This calculation does not estimate Gaia detection completeness.

Use `inclination.mutual(90, 60, 0)` for an example in degrees. A zero node difference gives the minimum angle for these directed inclinations. Transit measurements generally leave the inner node unknown. Marginalize the geometry under a population model before inferring physical alignment.

## Sample provenance

[hosts.csv](hosts.csv) records literature membership (1 = listed, 0 = absent) after simple name normalization. The 49 names include candidates and systems without precise inclinations. Verify identifiers and selection before fitting. The label pi Men also denotes HD 39091.

- xiao — [Xiao et al. 2026](https://doi.org/10.3847/2041-8213/aea15e), Table A1, 35 parent systems including the 19 used for inference.
- dai — [Dai, Wang & Li](https://arxiv.org/abs/2612.10883), Fig. 1, 21 hosts excluding the Solar System.
- masuda — [Masuda](https://arxiv.org/abs/2612.07913), Table 1, 13 hosts.

## Research status

This repository covers project design, geometry and statistical power. The proposed Hipparcos, Gaia DR4 and RV orbit fits, injection tests and hierarchical mass comparison remain future work. No epoch data or new orbital posteriors are included. Cite the source papers for published measurements.
