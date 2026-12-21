# GD 66 pulsation timing and astrometric constraints

[All projects](../README.md)

Run each analysis in its own working directory. The package names identify the original analysis stages. Related stages may retain different versions of the same module. Original notes describe the full data layout. Supply missing observational inputs separately.

| Source package | Starting points and notes |
|---|---|
| [GD66-Gaia-DR4](GD66-Gaia-DR4/) | [GUIDE.md](GD66-Gaia-DR4/GUIDE.md), [README.md](GD66-Gaia-DR4/README.md), [README.txt](GD66-Gaia-DR4/README.txt), [get.py](GD66-Gaia-DR4/get.py), [run.sh](GD66-Gaia-DR4/run.sh) |
| [GD66_DR4](GD66_DR4/) | [README.txt](GD66_DR4/README.txt), [get.py](GD66_DR4/get.py), [analyze.py](GD66_DR4/analyze.py), [check.py](GD66_DR4/check.py), [figure.py](GD66_DR4/figure.py) |
| [GD66_joint](GD66_joint/) | [GUIDE.md](GD66_joint/GUIDE.md), [get.py](GD66_joint/get.py), [extract.py](GD66_joint/extract.py), [joint.py](GD66_joint/joint.py), [multi.py](GD66_joint/multi.py) |

Install the Python dependencies with `python -m pip install -r requirements.txt` here. This list comes from static imports. Check any package-specific requirements for version constraints and native libraries.
