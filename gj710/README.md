# Joint radial velocity and astrometric fits

[All projects](../README.md)

Run each analysis in its own working directory. The package names identify the original analysis stages. Related stages may retain different versions of the same module. Original notes describe the full data layout. Supply missing observational inputs separately.

| Source package | Starting points and notes |
|---|---|
| [GJ710_Bayesian_DR4](GJ710_Bayesian_DR4/) | [README.md](GJ710_Bayesian_DR4/README.md), [run.py](GJ710_Bayesian_DR4/run.py), [fit.py](GJ710_Bayesian_DR4/inputs/fit.py), [detect.py](GJ710_Bayesian_DR4/detect.py), [model.cpp](GJ710_Bayesian_DR4/model.cpp) |
| [GJ710_DR4_supplement](GJ710_DR4_supplement/) | [README.txt](GJ710_DR4_supplement/README.txt), [query.py](GJ710_DR4_supplement/query.py), [eccentric.py](GJ710_DR4_supplement/eccentric.py), [lin.py](GJ710_DR4_supplement/lin.py) |
| [GJ710_RV_Gaia_DR4](GJ710_RV_Gaia_DR4/) | [README.md](GJ710_RV_Gaia_DR4/README.md), [fit.py](GJ710_RV_Gaia_DR4/fit.py), [fit.py](GJ710_RV_Gaia_DR4/noNEID/fit.py), [checks.py](GJ710_RV_Gaia_DR4/checks.py), [conditional.py](GJ710_RV_Gaia_DR4/conditional.py) |

Install the Python dependencies with `python -m pip install -r requirements.txt` here. This list comes from static imports. Check any package-specific requirements for version constraints and native libraries.
