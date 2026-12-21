# TESS light curves and the astrometric orbit of Gaia BH4

[All projects](../README.md)

Run each analysis in its own working directory. The package names identify the original analysis stages. Related stages may retain different versions of the same module. Original notes describe the full data layout. Supply missing observational inputs separately.

| Source package | Starting points and notes |
|---|---|
| [BH4_TESS_Gaia](BH4_TESS_Gaia/) | [README.txt](BH4_TESS_Gaia/README.txt), [fetch.py](BH4_TESS_Gaia/fetch.py), [prep.py](BH4_TESS_Gaia/prep.py), [run.sh](BH4_TESS_Gaia/run.sh), [batch.sh](BH4_TESS_Gaia/batch.sh) |
| [Gaia-BH4](Gaia-BH4/) | [README.md](Gaia-BH4/README.md), [README.txt](Gaia-BH4/bh4/README.txt), [README.txt](Gaia-BH4/injection/README.txt), [README.txt](Gaia-BH4/joint/README.txt), [fetch.py](Gaia-BH4/bh4/fetch.py) |

Install the Python dependencies with `python -m pip install -r requirements.txt` here. This list comes from static imports. Check any package-specific requirements for version constraints and native libraries.
