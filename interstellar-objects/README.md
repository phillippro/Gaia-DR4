# 星际天体搜寻 · Interstellar objects

[更新中文报告](phase2/Gaia_DR4_ISO_CN.pdf) · [八组结果及复现](phase2/README.md) · [Codex 入门](START_HERE.md) · [1,957 源筛选结果](baseline/results/screening.csv) · [优先复查的八组短弧](phase2/inputs/priority.csv) · [研究进度](phase2/STATUS.md)

Gaia DR4 中有 1,957 组未识别移动源。本项目用逐 CCD 天测、逐过境测光、MPC 短弧和地面巡天资料复核它们的观测关联，并以 Gaia 为观测者回溯 1I 和 2I 的历史观测。40 组初筛异常均有固定源污染证据，现有资料未确认星际天体。现已复核 8 组优先短弧，6 组在全部设定下强烈支持拆分，1 组受先验影响，1 组缺少第二次逐 CCD 测量。−4165652495 的两处位置在两次扫描中均出现。建议追查 −4172920543 的第一次过境。它们与先前的 8 组地面暂定关联是两组不同的源。

## Start in Codex

Select the `phillippro/Gaia-DR4` repository and use the `main` branch as the starting point. From the repository root run the following commands.

```bash
cd interstellar-objects
python3 start.py
```

The startup check uses only the Python standard library. It restores two large files locally, checks 222 archived files and confirms the working lists for 1,408 unresolved sources. Expect 8 priority sources with 15 qualifying along-scan slope measurements. Use Python 3.12, g++ and [the pinned packages](baseline/requirements.txt) for `python3 start.py --fit`, which checks four short-arc fits. See the [setup instructions](START_HERE.md) for a fresh environment.

### Continue after the eight-source review

> Read AGENTS.md, START_HERE.md and phase2/STATUS.md. Verify the saved results with bash phase2/replay.sh in a working copy. Prioritize the single transit 66409161580277857, estimate its two-dimensional admissible region and seek an independent epoch. Use the field visits of -4165652495 to test crowded-field photocentre drift. Preserve the archived snapshot. Save new results separately.

### Storage and interpretation

- The original [methods and data dictionary](baseline/README.md) and [analysis code](baseline/src/) are under `baseline/`. Run the startup check before running any legacy analysis. The older reproduction script writes results and logs in place, so use it on a separate copy.
- `snapshot-parts/` holds the 72,234,291-byte Gaia AF/XP window extract and the 32,726,016-byte DE440s kernel as ordered binary parts of up to 6 MiB. Allow about 101 MiB of extra disk space for reassembly. Each file is checked against [the original SHA-256 manifest](baseline/SHA256SUMS) before installation. All other analysis inputs are regular files. No archive service or Git LFS is needed for the startup checks.
- The slope threshold prioritizes observations for a linkage audit. A large slope in a single transit cannot establish a common orbit or interstellar origin. The [previous alerts](baseline/results/alerts_review.csv) and [empirical scan timings](baseline/results/actual_scan.csv) document separate tests.
- Data sources include ESA Gaia and DPAC, NASA JPL Horizons and DE440s, the Minor Planet Center, MAST Pan-STARRS DR2 and IRSA ZTF. See [queries](baseline/queries/) and the report for provenance and attribution.
