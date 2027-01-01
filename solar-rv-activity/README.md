# Solar RV activity mitigation · 太阳光谱活动噪声消除

Updated 2027-01-01; last execution checkpoint: 2026-12-31.

**Spectral line shapes help reduce RV scatter, but preservation of unknown small planetary signals through refitting and transfer to unseen stars remain unresolved.**

太阳光谱线形包含有用的活动信息；降低视向速度散布并不等于保留微弱行星信号。当前版本汇总已有结果和后续验证任务，不包含新的科学运行或探测声明。

Start with [current conclusions](CONCLUSIONS.md), then [A7's preservation audit](reports/A7_FINAL.md) and [A8's stopped numerical gate](reports/A8_STATUS.md). For another AI continuing the project, follow [restart instructions and provenance](PROVENANCE.md).

| Experiment | Result | Interpretation |
|---|---|---|
| A7: NEID solar, 193 FIT / 39 VAL nights | VAL scatter 1.561252 → 1.224079 m/s | Useful predictive information |
| A7: 25.3-day, 0.20 m/s injection | Full-refit signed gain 0.868064; frozen readout 1.000316 | Fails registered preservation interval [0.9, 1.1]; neither family advances to TEST |
| Simulator audit | Real solar RV labels calibrated the simulator | Unrestricted “label-free” claim withdrawn |
| Independent-star drift transfer | Held-out shape-energy ratio 1.02360 | Tested calibration worsens the metric |
| A8 synthetic solver audit | Five cases pass; extreme long-period/intercept case fails | No real-data fitting admitted |

These experiments use different samples and protocols and do not form a matched ranking. A7 also retains its failed strict numerical replay gate. A8's failing period is 10^7 days, outside the proposed 10–300-day search: it is an engineering finding, not a real-data sensitivity result.

The next step is to specify and independently audit rejection of ill-conditioned orbital estimates, complete the entire synthetic suite, and freeze the actual FIT/VAL folds before scientific execution. TEST remains closed under the current A7/A8 protocol.

This supplementary project is independent of Gaia astrometric analyses. This public package contains reports and handoff documentation only; full source, observations and intermediate products remain in the original astro workspace. No active cluster session name is established by this snapshot. Historical job-status statements in the reports refer to their dated checkpoints.

Read the [simulator correction](reports/E3_CORRECTION.md) and [stellar-transfer follow-up](reports/E4_DRIFT.md) before quoting earlier claims.
