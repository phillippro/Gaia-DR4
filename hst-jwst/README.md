# HST and JWST target selection and image analysis

[All projects](../README.md)

Run each analysis in its own working directory. The package names identify the original analysis stages. Related stages may retain different versions of the same module. Original notes describe the full data layout. Supply missing observational inputs separately.

| Source package | Starting points and notes |
|---|---|
| [Gaia_DR4_HST_JWST](Gaia_DR4_HST_JWST/) | [README.md](Gaia_DR4_HST_JWST/result/README.md), [run.py](Gaia_DR4_HST_JWST/code/run.py), [audit.py](Gaia_DR4_HST_JWST/code/audit.py), [batch.py](Gaia_DR4_HST_JWST/code/batch.py), [catalog.py](Gaia_DR4_HST_JWST/code/catalog.py) |

Install the Python dependencies with `python -m pip install -r requirements.txt` here. This list comes from static imports. Check any package-specific requirements for version constraints and native libraries.
