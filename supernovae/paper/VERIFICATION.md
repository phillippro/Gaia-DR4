# Verification record · Paper 1

The original survey archive is available in [GitHub revision 549c6ec](https://github.com/phillippro/Gaia-DR4/tree/549c6ec5a8ae9638cedef111d1c6f2b7a7952487/supernovae). This revision of the analysis concerns the three Paper 1 sources. The remaining 32 objects have not been reanalysed.

## Source and data checks

- All 27 digests supplied with the original download passed before changes. The current release has its own SHA256SUMS.
- The [source manifest](../data/ground/sources.json) records the ESA XML inputs, the two source articles, the VizieR response and the unpacked ESA HDF5 digest. The HDF5 member passed ZIP CRC verification. The [Gaia check](../output/gaia_audit.csv) matches source IDs, transit IDs and photometry for 123, 33 and 108 transits. The maximum absolute time difference from the archive CSV is below $10^{-10}$ d.
- The three [ground tables](../data/ground/) have 1,317 rows and no exact duplicate records. Dong S4 includes six upper limits. Tartaglia A.1/A.2 includes 106 limits and one I observation without an error at MJD 57863.515. The parser leaves this uncertainty empty. The reported B = 10.102 at MJD 58602.065 for SN 2015da and r = 12.46 at MJD 58077.9 for SN 2017hcc appear unusual but agree with the downloaded tables. They are outside the decline windows.
- The original SN 2015da host selection overlapped nine transits at days 764–832 in the fit. The new sensitivity analysis only uses epochs beyond day 1500 as its aggressive subtraction case for SN 2015da.
- The early Gaia XP event is a single transit. BP index 24 and RP indices 11 and 20 were masked. The adjacent pre-event test at MJD 57108.915 has an anomalously weak RP spectrum. It is not part of the host fit. The negative-control residual and the post-peak temperature discrepancy preclude a strong claim of cooling.
- The [first-epoch passband test](../output/xp_colour_test.csv) frees or rescales the BP normalization. Even the flexible fit lacks an upper temperature endpoint. The [injection study](../output/injections.csv) samples 1000 Gaussian realizations at each of four rest-frame temperatures using seed 20261226. It tests internal recovery only.

## Reproduction checks

Use the environment and full inputs from the [project guide](../README.md). The following commands repeat both public analysis entry points while leaving the primary tables untouched.

```sh
python scripts/gaia_dr4_sn_joint_fit.py --transits-csv data/gaia_dr4_sn_v3_transits.csv --ground-csv-dir data/ground --output-dir intermediate/replay
python scripts/gaia_dr4_sn_xp_calibrate.py --photpipe-lib intermediate/calibrations.h5 --output-dir intermediate/replay
python scripts/paper1_verify.py --replay intermediate/replay
```

The replay reuses the cached source response matrices and simulated templates. The independent runs compare numerical tables and all three covariance matrices. The verifier checks the supplementary colour test against the nominal likelihood. That supplementary test and the two figures are produced separately. Gain differences near zero are compared with an absolute tolerance of $10^{-11}$ to accommodate roundoff from subtracting chi-squares near 100. Deviance differences use an absolute tolerance of $10^{-10}$ for the same reason. The recorded uncertainties are conditional on the error models. They omit non-Gaussian changes of host aperture with scan direction and unmodelled calibration or spectral structure.

## Interpretation for the authors

建议以 ASASSN-15lh 的早期过境和分波段通量为文章主线。现阶段可以说明它比 Dong 等表 S4 中的首个 V 波段探测早约 5.15 天。尚不能把这次过境定性为独立前兆，也不宜报告亚天精度的爆炸时刻。峰后同日色温差异在允许 BP、RP 分别归一化后仍存在，应优先核对逐 CCD 标志、宿主扫描方向效应和同期紫外光谱能量分布。两颗 IIn 型的衰减率对比可以单独成文。更新的分析与早期版本均可通过版本历史追溯。

The 26 December replay matched all 16 CSV outputs of the two entry points and all three covariance matrices. Initial comparisons found roundoff near zero in the likelihood differences. The documented absolute tolerances apply only to the two difference columns. Flux columns retain a separate absolute tolerance of $10^{-28}$ and relative tolerance of $10^{-7}$. The full recomputation used the local calibration library. To regenerate the derived caches from scratch in a new directory, extract only the project files outside `intermediate/` and follow the fresh setup in the guide.
