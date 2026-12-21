# Local reference calibration and RV tests of Proxima c

[All projects](../README.md)

Run each analysis in its own working directory. The package names identify the original analysis stages. Related stages may retain different versions of the same module. Original notes describe the full data layout. Supply missing observational inputs separately.

| Source package | Starting points and notes |
|---|---|
| [Proxima_DR4_RV](Proxima_DR4_RV/) | [README.md](Proxima_DR4_RV/README.md), [fit.py](Proxima_DR4_RV/fit.py), [prep.py](Proxima_DR4_RV/prep.py), [modern.py](Proxima_DR4_RV/modern.py), [new.py](Proxima_DR4_RV/new.py) |
| [Proxima_DR4_Validation](Proxima_DR4_Validation/) | [README.md](Proxima_DR4_Validation/README.md), [query.py](Proxima_DR4_Validation/query.py), [run.sh](Proxima_DR4_Validation/run.sh), [assess.py](Proxima_DR4_Validation/assess.py), [block.py](Proxima_DR4_Validation/block.py) |

Install the Python dependencies with `python -m pip install -r requirements.txt` here. This list comes from static imports. Check any package-specific requirements for version constraints and native libraries.
