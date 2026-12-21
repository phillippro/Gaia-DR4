# Companion orbits and migration experiments in HAT-P-7

[All projects](../README.md)

Run each analysis in its own working directory. The package names identify the original analysis stages. Related stages may retain different versions of the same module. Original notes describe the full data layout. Supply missing observational inputs separately.

| Source package | Starting points and notes |
|---|---|
| [HAT-P-7_NRM_analysis](HAT-P-7_NRM_analysis/) | [fit.py](HAT-P-7_NRM_analysis/fit.py), [blind.py](HAT-P-7_NRM_analysis/blind.py), [cal.py](HAT-P-7_NRM_analysis/cal.py), [check12.py](HAT-P-7_NRM_analysis/check12.py), [download.py](HAT-P-7_NRM_analysis/download.py) |
| [HAT-P-7_Postdoc_EN_192](HAT-P-7_Postdoc_EN_192/) | [README.txt](HAT-P-7_Postdoc_EN_192/batch/README.txt), [README.txt](HAT-P-7_Postdoc_EN_192/cascade/README.txt), [README_JOINT.txt](HAT-P-7_Postdoc_EN_192/joint/README_JOINT.txt), [run.py](HAT-P-7_Postdoc_EN_192/cascade/run.py), [requirements.txt](HAT-P-7_Postdoc_EN_192/requirements.txt) |
| [HAT-P-7_cascade](HAT-P-7_cascade/) | [README.txt](HAT-P-7_cascade/README.txt), [run.py](HAT-P-7_cascade/run.py), [bridge.py](HAT-P-7_cascade/bridge.py), [check.py](HAT-P-7_cascade/check.py), [compare.py](HAT-P-7_cascade/compare.py) |
| [HAT-P-7c_Bayesian](HAT-P-7c_Bayesian/) | [NOTES.md](HAT-P-7c_Bayesian/NOTES.md), [bayes.py](HAT-P-7c_Bayesian/bayes.py), [combine.py](HAT-P-7c_Bayesian/combine.py), [data.py](HAT-P-7c_Bayesian/data.py), [engine.cpp](HAT-P-7c_Bayesian/engine.cpp) |
| [HAT-P-7c_DR4](HAT-P-7c_DR4/) | [README.md](HAT-P-7c_DR4/README.md), [get.py](HAT-P-7c_DR4/get.py), [test.py](HAT-P-7c_DR4/test.py), [data.py](HAT-P-7c_DR4/data.py), [epoch.py](HAT-P-7c_DR4/epoch.py) |
| [HAT-P-7c_KPF](HAT-P-7c_KPF/) | [START.md](HAT-P-7c_KPF/START.md), [NOTES.md](HAT-P-7c_KPF/NOTES.md), [basic.py](HAT-P-7c_KPF/basic.py), [comb.py](HAT-P-7c_KPF/comb.py), [combine.py](HAT-P-7c_KPF/combine.py) |
| [HAT-P-7c_analysis](HAT-P-7c_analysis/) | [README.txt](HAT-P-7c_analysis/README.txt), [ao.py](HAT-P-7c_analysis/ao.py), [aotest.py](HAT-P-7c_analysis/aotest.py), [cal.py](HAT-P-7c_analysis/cal.py), [cp.py](HAT-P-7c_analysis/cp.py) |
| [HAT-P-7c_joint_NRM](HAT-P-7c_joint_NRM/) | [README_JOINT.txt](HAT-P-7c_joint_NRM/README_JOINT.txt), [NOTES.md](HAT-P-7c_joint_NRM/NOTES.md), [audit.py](HAT-P-7c_joint_NRM/audit.py), [combine.py](HAT-P-7c_joint_NRM/combine.py), [data.py](HAT-P-7c_joint_NRM/data.py) |
| [hat-p-7-cascade](hat-p-7-cascade/) | [README.md](hat-p-7-cascade/README.md), [README.txt](hat-p-7-cascade/batch/README.txt), [README.txt](hat-p-7-cascade/cascade/README.txt), [README_JOINT.txt](hat-p-7-cascade/joint/README_JOINT.txt), [run.py](hat-p-7-cascade/cascade/run.py) |

Install the Python dependencies with `python -m pip install -r requirements.txt` here. This list comes from static imports. Check any package-specific requirements for version constraints and native libraries.
