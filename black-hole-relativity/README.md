# Relativistic orbit tests and injection experiments

[All projects](../README.md)

Run each analysis in its own working directory. The package names identify the original analysis stages. Related stages may retain different versions of the same module. Original notes describe the full data layout. Supply missing observational inputs separately.

| Source package | Starting points and notes |
|---|---|
| [Gaia_BH_1PN](Gaia_BH_1PN/) | [README.txt](Gaia_BH_1PN/README.txt), [fit.py](Gaia_BH_1PN/fit.py), [prep.py](Gaia_BH_1PN/prep.py), [run.py](Gaia_BH_1PN/run.py), [alt.sh](Gaia_BH_1PN/alt.sh) |
| [Gaia_BH_GR_pilot](Gaia_BH_GR_pilot/) | [README.md](Gaia_BH_GR_pilot/README.md), [pilot.py](Gaia_BH_GR_pilot/pilot.py), [schedule.py](Gaia_BH_GR_pilot/schedule.py) |
| [Gaia_BH_Injection](Gaia_BH_Injection/) | [README.txt](Gaia_BH_Injection/README.txt), [nonlinear.py](Gaia_BH_Injection/nonlinear.py), [plot.py](Gaia_BH_Injection/plot.py), [qk.cpp](Gaia_BH_Injection/qk.cpp), [runnl.sh](Gaia_BH_Injection/runnl.sh) |
| [Gaia_BH_student](Gaia_BH_student/) | [README.md](Gaia_BH_student/README.md), [fetch.py](Gaia_BH_student/fetch.py), [audit.py](Gaia_BH_student/audit.py), [pilot.py](Gaia_BH_student/pilot.py), [schedule.py](Gaia_BH_student/schedule.py) |

Install the Python dependencies with `python -m pip install -r requirements.txt` here. This list comes from static imports. Check any package-specific requirements for version constraints and native libraries.
