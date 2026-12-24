# HD 41004 · Blending and orbital signals in Gaia DR4

[**Read the paper (PDF)**](paper/output/pdf/HD41004_paper.pdf) · [**Explore the Gaia fits**](https://phillippro.github.io/Gaia-DR4/hd41004/paper/output/HD41004_Gaia_DR4.html) · [Reproduce the results](paper/REPRODUCE.md) · [All projects](../README.md)

**HD 41004 A 的 Gaia DR4 天测拟合**　[论文草稿](paper/output/pdf/HD41004_paper.pdf)第 5 页给出 42 次过境的沿扫描方向拟合与残差，第 16 页展示联合轨道的天球投影。两种周期的拟合位置仅相差 0.023 mas（均方根），尚不能据此确定行星的周期或质量。[学生复验任务](#学生复验任务)

## Gaia DR4 fits · Working paper of 24 December 2026

Can the light from B make Gaia favour the wrong planetary period around A? We fit 42 Gaia transits using velocities from 149 CORALIE spectra. The 821- and 963-day fits differ by only **0.023 mas RMS** after the image correction. These data leave the period and mass of Ab unresolved.

[![Gaia DR4 positions of HD 41004 A, two fitted orbital signals, residuals and predictions for withheld observing groups.](paper/figures/gaia_fit.png)](paper/figures/gaia_fit.png)

**Figure 3, page 5.** Each transit measures one position along the scan. The lower panels compare both models after subtracting the same reference motion, then show the residuals with and without the observations used in fitting. [Figure 13, page 16](paper/figures/gaia_joint.png) shows the joint Gaia, CORALIE and SOAR fits on the sky. These are our fits to the released measurements.

### What the tests show

- **Observed positions.** With each observing group withheld in turn, the prediction error falls from 0.686 mas RMS for the released positions to 0.380 mas with [projected separation terms](paper/figures/scan_bias.png) and 0.292 mas after [image correction](paper/figures/prediction.png).
- **Simulated blends.** Two models with no planetary displacement reproduce the [91-day peak](paper/figures/circular.png). With an [821-day orbit injected](paper/figures/blend_signal.png), one centroid model favours 963 days by more than ten to one in 769 of 1,024 trials. Modelling the projected separation reduces this to one trial. The counts apply to the simulated images and the scans of this star.
- **Other close pairs.** We explored ten southern pairs and tested a fixed rule on eleven northern pairs. For [six of seven northern pairs](paper/figures/peak_test.png) with a mixture of single and multiple peaks, correcting only the single-peak visits improves on the released positions. This measures prediction error. Independent orbits are needed to check mass recovery.

[Article text](paper/manuscript.md) · [LaTeX](paper/manuscript.tex) · [Figures](paper/figures/) · [Transit table](paper/data/gaia_fit.tsv) · [Analysis and publication plan](paper/README.md)

For offline use, download the [standalone HTML viewer](paper/output/HD41004_Gaia_DR4.html) and open it in a browser. To make the portable LaTeX and analysis ZIP files, run `python3 build_package.py` from `hd41004/paper/`. The [reproduction guide](paper/REPRODUCE.md) describes the 55 public inputs and the tests that work without downloading them.

## Joint orbit and component injection tests · 23 December 2026

[Results and reproduction](continuation/README.md) · [Comparison figure](continuation/results/comparison.png) · [Run the analysis](continuation/run.sh)

The shared A–B orbit fit uses 149 primary velocities, 103 secondary velocities and nine relative positions. Two 963-day fits place periastron 136 days apart within the same observing gap. A separate forecast tests how much motion from either component enters the fitted primary centroid at three flux ratios. It uses synthetic images at predicted scan times. The real Gaia data used in the subsequent article were unavailable for that forecast.

### Follow-up on the orbit and observing strategy

[Two-page summary (PDF)](continuation/output/pdf/HD41004_followup.pdf) · [Findings and next observations](continuation/FOLLOWUP.md) · [Proper motion and blending](continuation/followup/proper_motion.png) · [Observing plan](continuation/followup/observing_plan.png)

The follow-up checks two additional speckle measurements, 117 Hipparcos scans and the calibrated Hipparcos–Gaia motion difference. The scans and the motion difference enter separate fits. Synthetic images test possible blending biases. Three-body integrations flag a problem with the original 1,449-day fit. Simulated velocities compare six visits through March 2029 with six through March 2032.

## 学生复验任务

[代码检查入口](HD41004_DR4/fit.py) · [报告索引](../README.md)

先将 CORALIE 按仪器时期拆分。分别向主星和伴星注入信号，图像层重拟合混光后再拟合双星长期轨道。比较 963 天相位和回收振幅，按光比分组给出条件上限。

**运行前检查**　请在副本中安装本目录 requirements.txt，先阅读 [HD41004_DR4/fit.py](HD41004_DR4/fit.py) 的输入路径和原包说明。不同阶段可能需切换工作目录。原始表不随本指南提供。将长编号按文本读取，记录档案版本、时间系统和单位。

**提交材料**　保留输入清单、运行命令、筛选前后样本数及一张对照图。注明假设、失败案例及仍缺的数据。

## Original packages

Run each analysis in its own working directory. The package names identify the original analysis stages. Related stages may retain different versions of the same module. Original notes describe the full data layout. Supply missing observational inputs separately.

| Source package | Starting points and notes |
|---|---|
| [HD41004-Gaia-DR4](HD41004-Gaia-DR4/) | [README.md](HD41004-Gaia-DR4/README.md), [README.txt](HD41004-Gaia-DR4/HD41004/README.txt), [README.txt](HD41004-Gaia-DR4/HD41004_Empirical_PSF/README.txt), [README.txt](HD41004-Gaia-DR4/HD41004_Joint/README.txt), [README.txt](HD41004-Gaia-DR4/HD41004_images/README.txt) |
| [HD41004_DR4](HD41004_DR4/) | [README.txt](HD41004_DR4/README.txt), [fit.py](HD41004_DR4/fit.py) |
| [HD41004_Empirical_PSF](HD41004_Empirical_PSF/) | [README.txt](HD41004_Empirical_PSF/README.txt), [run.sh](HD41004_Empirical_PSF/run.sh), [analysis.py](HD41004_Empirical_PSF/analysis.py), [basevalidation.py](HD41004_Empirical_PSF/basevalidation.py), [calibrate.py](HD41004_Empirical_PSF/calibrate.py) |
| [HD41004_Image_Fit](HD41004_Image_Fit/) | [README.txt](HD41004_Image_Fit/README.txt), [run.py](HD41004_Image_Fit/run.py), [analysis.py](HD41004_Image_Fit/analysis.py), [figure.py](HD41004_Image_Fit/figure.py), [orbit.py](HD41004_Image_Fit/orbit.py) |
| [HD41004_Injection_Recovery](HD41004_Injection_Recovery/) | [README.txt](HD41004_Injection_Recovery/README.txt), [run.sh](HD41004_Injection_Recovery/run.sh), [analysis.py](HD41004_Injection_Recovery/analysis.py), [basevalidation.py](HD41004_Injection_Recovery/basevalidation.py), [boundary.py](HD41004_Injection_Recovery/boundary.py) |
| [HD41004_Joint_Bayesian](HD41004_Joint_Bayesian/) | [README.txt](HD41004_Joint_Bayesian/README.txt), [run.sh](HD41004_Joint_Bayesian/run.sh), [figure.py](HD41004_Joint_Bayesian/figure.py), [independent.py](HD41004_Joint_Bayesian/independent.py), [joint.py](HD41004_Joint_Bayesian/joint.py) |
| [HD41004_Student](HD41004_Student/) | [README.txt](HD41004_Student/HD41004/README.txt), [fit.py](HD41004_Student/HD41004/fit.py), [reproduce.py](HD41004_Student/reproduce.py) |

Install the Python dependencies with `python -m pip install -r requirements.txt` here. This list comes from static imports. Check any package-specific requirements for version constraints and native libraries.
