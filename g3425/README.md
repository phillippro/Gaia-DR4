# Spectroscopic tests of a hidden inner binary in G3425

## 隐藏的 F 星能否躲过光谱搜索？

[中文研究报告](study.pdf) · [原项目代码](G3425_FD3_recovery/check.py)

历史报告中六夜 CFHT 与 Keck 光谱未能以 95% 置信度排除内双星。仓库另有 LAMOST 注入实验，两套观测必须独立编号。

历史数字来自 G3425_companion_EN.pdf 与 G3425_FD3_recovery。本版未重新拟合观测。

### 数据准备

读取 nights.csv 对照蓝红臂与原始曝光，保留原生像素和误差。用无注入光谱建立空白对照，核实模板温度、光比与转动展宽。

### 方法与对照

分别传播 11.76 与 24.99 天的周期和相位后验，预测 F 星相对红巨星的速度。将展宽模板注入原光谱，再重做连续谱与解混。

### 验收标准

画光比和转速二维恢复率图。按两种速度预测分布重叠最小选择后随夜。不能把某个固定模板的未检出推广到所有 F 星。

**运行前检查**　请在副本中安装本目录 requirements.txt，先阅读 [G3425_FD3_recovery/check.py](G3425_FD3_recovery/check.py) 的输入路径和原包说明。不同阶段可能需切换工作目录。原始表不随本指南提供。将长编号按文本读取，记录档案版本、时间系统和单位。

**提交材料**　保留输入清单、运行命令、筛选前后样本数及一张对照图。注明假设、失败案例及仍缺的数据。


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
