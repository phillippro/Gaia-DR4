# Spectroscopic tests of a hidden inner binary in G3425

[All projects](../README.md)

Run each analysis in its own working directory. The package names identify the original analysis stages. Related stages may retain different versions of the same module. Original notes describe the full data layout. Supply missing observational inputs separately.

| Source package | Starting points and notes |
|---|---|
| [G3425_FD3_recovery](G3425_FD3_recovery/) | [README.txt](G3425_FD3_recovery/README.txt), [check.py](G3425_FD3_recovery/check.py), [paper_profiles.py](G3425_FD3_recovery/paper_profiles.py), [prepare.py](G3425_FD3_recovery/prepare.py), [residuals.py](G3425_FD3_recovery/residuals.py) |
| [G3425_LAMOST_injection](G3425_LAMOST_injection/) | [README.txt](G3425_LAMOST_injection/README.txt), [test.py](G3425_LAMOST_injection/test.py), [compat.py](G3425_LAMOST_injection/compat.py), [phase.py](G3425_LAMOST_injection/phase.py) |
| [G3425_MC_recovery](G3425_MC_recovery/) | [README.txt](G3425_MC_recovery/mc/README.txt), [run.py](G3425_MC_recovery/mc/run.py), [test.py](G3425_MC_recovery/native/test.py), [solve.py](G3425_MC_recovery/solve.py), [report.py](G3425_MC_recovery/mc/report.py) |
| [G3425_bright_anchor_fit](G3425_bright_anchor_fit/) | [README.txt](G3425_bright_anchor_fit/README.txt), [bright_fit.py](G3425_bright_anchor_fit/bright_fit.py), [gaia.py](G3425_bright_anchor_fit/gaia.py), [match.py](G3425_bright_anchor_fit/match.py) |
| [G3425_core_UV_audit](G3425_core_UV_audit/) | [README.txt](G3425_core_UV_audit/README.txt), [calc.py](G3425_core_UV_audit/calc.py), [cf.py](G3425_core_UV_audit/cf.py), [fixed.py](G3425_core_UV_audit/fixed.py), [lines.py](G3425_core_UV_audit/lines.py) |
| [G3425_joint_fit](G3425_joint_fit/) | [README.txt](G3425_joint_fit/README.txt), [analysis.py](G3425_joint_fit/analysis.py), [sens.py](G3425_joint_fit/sens.py) |
| [G3425_model_check](G3425_model_check/) | [README.md](G3425_model_check/README.md), [run.py](G3425_model_check/run.py), [base.py](G3425_model_check/base.py), [examples.py](G3425_model_check/examples.py), [expanded.py](G3425_model_check/expanded.py) |
| [G3425_posterior_injections](G3425_posterior_injections/) | [README.txt](G3425_posterior_injections/README.txt), [refine.py](G3425_posterior_injections/refine.py), [sed_narrow_analysis.py](G3425_posterior_injections/sed_narrow_analysis.py), [analysis.py](G3425_posterior_injections/sed_wide/analysis.py), [bright_fit.py](G3425_posterior_injections/anchors/bright_fit.py) |
| [G3425_reference_calibration](G3425_reference_calibration/) | [README.txt](G3425_reference_calibration/README.txt), [cal.py](G3425_reference_calibration/cal.py), [epochs.py](G3425_reference_calibration/epochs.py), [qs.py](G3425_reference_calibration/qs.py), [qstat.py](G3425_reference_calibration/qstat.py) |
| [G3425_triple_search](G3425_triple_search/) | [README.md](G3425_triple_search/README.md), [run.sh](G3425_triple_search/run.sh), [prep.py](G3425_triple_search/source/prep.py), [verify.py](G3425_triple_search/verify.py), [blind.py](G3425_triple_search/source/blind.py) |

Install the Python dependencies with `python -m pip install -r requirements.txt` here. This list comes from static imports. Check any package-specific requirements for version constraints and native libraries.

Review temporary paths such as /tmp/g34spec and set FDROOT and SEDROOT where applicable. Spectra must be obtained separately.
