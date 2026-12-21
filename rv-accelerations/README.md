# RV survey matches to astrometric accelerations

[All projects](../README.md)

Run each analysis in its own working directory. The package names identify the original analysis stages. Related stages may retain different versions of the same module. Original notes describe the full data layout. Supply missing observational inputs separately.

| Source package | Starting points and notes |
|---|---|
| [Gaia_DR4_EPRV](Gaia_DR4_EPRV/) | [README.txt](Gaia_DR4_EPRV/README.txt), [query.sh](Gaia_DR4_EPRV/query.sh), [run.py](Gaia_DR4_EPRV/run.py), [fetch_gaia.sh](Gaia_DR4_EPRV/fetch_gaia.sh), [summary.py](Gaia_DR4_EPRV/summary.py) |
| [Gaia_DR4_crossmatch](Gaia_DR4_crossmatch/) | [README_Gaia.txt](Gaia_DR4_crossmatch/README_Gaia.txt), [Gaia_DR4_trends.adql](Gaia_DR4_crossmatch/Gaia_DR4_trends.adql), [screen.py](Gaia_DR4_crossmatch/screen.py) |

Install the Python dependencies with `python -m pip install -r requirements.txt` here. This list comes from static imports. Check any package-specific requirements for version constraints and native libraries.
