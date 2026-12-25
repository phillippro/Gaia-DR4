# RV archive and Gaia DR4 · 视向速度与天测联合复核

**24 December 2026** · [15-page report and figures](RV_Gaia_supervised_20261224.pdf) · [200 targets to check](results/observed/follow_up.csv) · [Methods and column guide](METHODS.md) · [Parent project](../)

从 8,184 个地面视向速度数据目录中筛选信号，并用 Gaia DR4 逐历元天测交叉检验。1,278 个入选源中，1 个过境次数不足，另有 3 个源的位置与宿主记录不符。其余 1,274 个源中，89 个通过严格周期检验，111 个同时具有 RV 斜率和天测加速度。两组没有重叠。**目前没有确认新行星。** 下方命令可离线复核每个筛选结果和模拟恢复率。

## What the two lists mean

| Start here | Selection | Scientific limit |
| --- | --- | --- |
| [89 periodic cases](results/observed/periodic.csv) | The RV period improves predictions of held-out Gaia visits with both standard and accelerated sky motion. It also meets the score, period agreement and coverage cuts. | Stellar activity, companions that emit light and aliases remain possible. |
| [111 trend cases](results/observed/trends.csv) | Independent tests find an RV slope and curvature of the position on the sky. | Only 57 have any RVs during Gaia. The two changes may have different causes. |
| [95 initially unlabelled fits](results/observed/unlabelled.csv) | The original selection lacked both an input label and a Gaia catalogue period. | Two also pass the strict period test. Both [HIP48411](https://arxiv.org/pdf/2612.26186#page=4) and [HD77065](https://www.aanda.org/articles/aa/pdf/2016/04/aa27581-15.pdf#page=10) have published RV signals. |

The [screening table](results/observed/screen.csv) contains 1,274 reviewable fits. The [four holds](results/observed/holds.csv) are separate. The two main lists share no sources in this run. The follow-up file records the checks each star still needs. **No new planet is confirmed.**

## Two examples

- **HD 85488 b / HIP48411** · The [targeted joint fit](results/observed/hip48411.csv) gives 402.78 days and a mass of 2.16 Jupiter masses with a central 68% interval of 1.92–2.39. Changing from 45 to 51 Gaia visits shifts the median to 2.01. The fit assumes negligible companion light and propagates the adopted stellar-mass uncertainty. See report pages 4–6.
- **HD204385** · With a separate instrument offset, the [follow-up fit](results/observed/rv_followup.csv) gives about 1,422 days and a **minimum** mass of 0.282 Jupiter masses. Independent Gaia support is weak. Check long activity cycles and correlated RV residuals. See report pages 7–8.

## Verify offline

Run from the repository root with Python 3.9 or newer. Only the standard library is needed.

```sh
python3 rv-accelerations/rv-archive/verify.py
python3 rv-accelerations/rv-archive/verify.py --target HIP48411
python3 rv-accelerations/rv-archive/test_review.py -v
```

An archive name or exact Gaia DR4 source ID works with `--target`. Read Gaia IDs as **text** in spreadsheets. Empty diagnostic fields indicate unavailable tests. The verifier checks the [file hashes](SHA256SUMS), recomputes list membership from the derived diagnostics, checks joins and posterior intervals, and replays selection on 4,997 synthetic cases. It performs no network requests, job submissions or orbital fits.

## How selective is the search?

| Simulation test | No companion | Injected signals |
| --- | ---: | ---: |
| [Strict periodic review](results/simulation/period_recovery.csv) | 1 / 995 selected | 125 / 3,951 correct periods and 2 additional wrong periods |
| [Joint trend review](results/simulation/trend_recovery.csv) | 1 / 1,000 selected | 200 / 3,997 show both trends |

The strict period rule recovered **3.2%** of assessed injected periods. This low recovery makes the broad screening table important for future work. The trend test measures changes over time. It has no period-recovery criterion. These experiments reuse 50 observing schedules and cannot establish the purity of the observed lists.

The public release contains the report, derived tables, anonymized simulation diagnostics and verification code. Individual RV and Gaia measurements, original data files, sampler chains, private software and cluster records remain outside Git. The complete working bundle mentioned on page 15 is separate from this public release. The [HipDR4 study](../HipDR4/) starts from a different sample.
