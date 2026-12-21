# White dwarf timing and astrometric injection tests

[All projects](../README.md)

Run each analysis in its own working directory. The package names identify the original analysis stages. Related stages may retain different versions of the same module. Original notes describe the full data layout. Supply missing observational inputs separately.

| Source package | Starting points and notes |
|---|---|
| [GD133_DR4_M0_M1](GD133_DR4_M0_M1/) | [README.txt](GD133_DR4_M0_M1/README.txt), [fit.py](GD133_DR4_M0_M1/fit.py), [NOTES.md](GD133_DR4_M0_M1/NOTES.md), [bound.py](GD133_DR4_M0_M1/bound.py), [residuals.py](GD133_DR4_M0_M1/residuals.py) |
| [GD133_Gaia_DR4](GD133_Gaia_DR4/) | [README.txt](GD133_Gaia_DR4/README.txt) |
| [GD133_Injection](GD133_Injection/) | [README.txt](GD133_Injection/README.txt), [run.py](GD133_Injection/run.py), [plot.py](GD133_Injection/plot.py), [summary.py](GD133_Injection/summary.py), [validate.py](GD133_Injection/validate.py) |

Install the Python dependencies with `python -m pip install -r requirements.txt` here. This list comes from static imports. Check any package-specific requirements for version constraints and native libraries.
