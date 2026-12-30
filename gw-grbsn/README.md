# Gaia DR4 transient photometry · 引力波与伽马暴光学对应体

**What did Gaia sample near each transient?** This study groups 963 archived Gaia transits into 515 visits at 15 matched positions. It covers 12 active galactic nuclei (AGNs), eight gamma-ray bursts (GRBs) and the position of the kilonova AT2017gfo. The supplied search found no source within 2.5″ at six positions, including AT2017gfo. An empty cone gives no flux limit.

**主要结果**　12 个活动星系核中，8 个在文献峰值前后 45 天内有观测。J1409 有 3 次访视超过光变筛选阈值，J1636 有 1 次。两者都只有二维天区关联，光变本身不能确认引力波对应体。SN 2017iuk 匹配位置的总光在观测者系 20.38 天内变暗 0.983 ± 0.017 等。该误差只包含测光统计误差，未扣除宿主星系和余辉。

[Analysis and limitations](ANALYSIS.md) · [Target table](results/targets.csv) · [Visit photometry](results/visits.csv) · [GW pairings](results/gw_pairs.csv) · [Position checks](results/position_checks.csv)

![Gaia visits around optical peaks, GRB-SN photometry, AGN brightening and simulated recovery at the observed cadence](results/visit_diagnostics.png)

### GW190521 and the J1249 flare · 专题工作稿

[Working draft PDF](gw190521/output/pdf/Gaia_GW190521.pdf) · [LaTeX ZIP](gw190521/output/Gaia_GW190521_LaTeX.zip) · [Source](gw190521/manuscript/) · [Data, code and reproduction guide](gw190521/)

The survey found one Gaia visit near the optical peak of ZTF19abanrhr. A follow-up withholds that visit to test predictions for the rise and uses ZTF images to measure the r-band increase of **37.87 ± 4.40 μJy**. At an assumed unlensed isotropic-equivalent thermal luminosity of 10⁴⁸ erg s⁻¹, the proposed 0.10 solar-mass star 20 kpc in front of the quasar can add at most **5.54 μJy**. This unrefereed study places a conditional limit on host-galaxy microlensing. It does not establish a GW association.

专题分析利用 Gaia 在耀发上升阶段的一次访视检验光变预测，并用 ZTF 图像约束宿主星系内的恒星微透镜模型。该工作稿未经同行评议，结果不能确认耀发与 GW190521 存在物理关联。

### What the data support

- **SN 2017iuk / GRB 171205A** has two visits. Their total G magnitudes are 18.632 ± 0.010 and 19.615 ± 0.013. The other two GRB-SN candidates have just one visit each. All three lack an off-event Gaia baseline.
- **J1409 and J1636** show the largest optical excursions among eight AGNs with peak coverage. Both occur only in the sky-projected pair list of [Veronesi et al.](https://arxiv.org/pdf/2405.05318). The photometry cannot identify a GW cause.
- **J1249 / ZTF19abanrhr** has just one visit in the ±45 day window. Its largest post-GW190521 score occurs 134 days after the published optical peak. The [pair table](results/gw_pairs.csv) distinguishes the broad search from peak coverage.
- **Simulated cadence test**. Of 210 pre-event windows with a one-magnitude synthetic flare added, 98 cross the score threshold on at least one visit and 38 on two or more. These fractions apply to this sample and injection model.

### Reproduce the results offline · 离线复验

Run from `gw-grbsn/` with Python 3.9 or later. The table replay uses only the standard library. The tests for the live adapter run when its dependencies are present.

```bash
python3 scripts/replay.py --check
python3 -m unittest discover -s tests -v
shasum -a 256 -c SHA256SUMS
```

To rebuild all eight tables and the figure in a separate directory, install the optional packages in an isolated environment.

```bash
python3 -m pip install -r requirements.txt
python3 scripts/replay.py --out runs/rebuilt --plot
```

Omit `--out` to regenerate `results/`. The PNG can differ across Matplotlib versions. The checksum manifest covers the distributed files. The read-only `--check` compares all eight CSVs byte for byte. Open Gaia source and transit identifiers as text to preserve every digit.

### Optional archive refresh · 可选在线更新

```bash
python3 scripts/gaia_dr4_gw_grbsn_search.py --out runs/fresh
python3 scripts/replay.py --data runs/fresh --plot
```

The first command requires an available [ESA Gaia Archive](https://gea.esac.esa.int/archive/) serving the supplied DR4 schema and DataLink products. Choose a **new directory** for each refresh. The command retains cone candidates, query tables and per-source photometry under `intermediate/` in that run. It creates its own `results/` and preserves the distributed snapshot. Failed photometry requests stop the run. A blank XP flag means unknown or untested.

The online adapter was exercised with local responses reconstructed from the supplied data. The analysis here uses the original archived photometry. For legacy transit-level values, see the [original release](https://github.com/phillippro/Gaia-DR4/tree/9fda28b17432f8cd194fb0898c8d93c7a418a3fd/gw-grbsn).
