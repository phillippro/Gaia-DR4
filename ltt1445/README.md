# Relative astrometry of the LTT 1445 triple

[All projects](../README.md)

Run each analysis in its own working directory. The package names identify the original analysis stages. Related stages may retain different versions of the same module. Original notes describe the full data layout. Supply missing observational inputs separately.

| Source package | Starting points and notes |
|---|---|
| [LTT1445_joint](LTT1445_joint/) | [README.md](LTT1445_joint/README.md), [fit.py](LTT1445_joint/fit.py), [prep.py](LTT1445_joint/prep.py), [body.cpp](LTT1445_joint/body.cpp), [figs.py](LTT1445_joint/figs.py) |
| [ltt1445-gaia-dr4](ltt1445-gaia-dr4/) | [README.md](ltt1445-gaia-dr4/README.md), [run.sh](ltt1445-gaia-dr4/run.sh), [fit.py](ltt1445-gaia-dr4/src/fit.py), [prep.py](ltt1445-gaia-dr4/src/prep.py), [requirements.txt](ltt1445-gaia-dr4/requirements.txt) |

Install the Python dependencies with `python -m pip install -r requirements.txt` here. This list comes from static imports. Check any package-specific requirements for version constraints and native libraries.
