# Provenance and continuation

Published 2027-01-01 from the solar RV workspace `Documents/projects/dwarfs/data/combined_triage/sun`. The operational copy is on astro under `~/Documents/projects/dwarfs/data/combined_triage/sun/`; the local copy supports editing and review.

This is a report snapshot, not a full code/data migration or a new scientific verification. The report files below are copied byte-for-byte. Their internal paths refer to the original workspace and are not promises that those dependencies are included here. Historical claims are qualified by the newer conclusions and dated correction reports.

| Published report | Original path under sun/ | Original SHA-256 |
|---|---|---|
| [reports/A7_FINAL.md](reports/A7_FINAL.md) | `bench/A7_PRESERVATION_AND_EIV/FINAL_A7_20261017.md` | `69e6fbf979797154d66144b1af150de86735a9574d9be692d66fe89520e1404f` |
| [reports/A8_STATUS.md](reports/A8_STATUS.md) | `bench/A8_OOF_JOINT_20261231/FINAL_STATUS_20261231.md` | `76002cf6fe24fe494a683f3f2e17696c65d15eaa2bcf8a4f29384aed7dda4167` |
| [reports/E3_CORRECTION.md](reports/E3_CORRECTION.md) | `bench/E3_followup.md` | `cc8ee33e97353023d3fcd6e90432d2af9931d4c31dc3ddeac4ff4064395ef903` |
| [reports/E4_DRIFT.md](reports/E4_DRIFT.md) | `bench/E4_drift.md` | `ce1b34cf15a1f342720f7eb0e3ea2e9e4d1f56cd4873b3cab302f0fc36410940` |

The README and CONCLUSIONS are adapted summaries of `README.md` and `bench/CONCLUSIONS_20270101.md` in that workspace. Original synthesis SHA-256: `073fefb36c224e9e84a46fa5bee01b07a588d41db4955297183c7dbfa81e13f8`. Relative links were adjusted and historical unmatched-baseline language clarified for this package.

## Where a new AI should start

1. Read this package's CONCLUSIONS, A7_FINAL and A8_STATUS in that order.
2. In the original workspace read `bench/HANDOFF.md` (latest dated corrections first), `bench/BENCHMARK.md`, and `bench/A8_OOF_JOINT_20261231/RUN_STATUS.json`.
3. Inspect A8's `EXECUTION_DRAFT.md`, `REVIEW.md`, `PROTOCOL_CLARIFICATION.md` and frozen `fixture_v1/RESULT.json`. Verify source and input hashes before executing anything. Do not treat source-readiness markers as numerical admission.
4. Register a new protocol/source version defining rejection of rank/condition-invalid orbital estimates. Preserve failed fixture_v1, input cohort, search range and strict tolerances. Complete source-binding/runtime fixes and independent numerical coverage, including OOF and selector/integration tests.
5. Only after all numerical gates pass, verify the real metadata clock and freeze actual FIT/VAL folds. Obtain scientific admission under the project protocol before the bounded comparison. Reuse completed A7 states. There is no automatic TEST release.

Heavy computation belongs on an assigned astro compute node. Check live jobs and node availability before launching; the last report's idle-node and stopped-job observations are not current status. Do not infer a tmux/Codex session name from this package. Keep observational results, conditional injections, synthetic numerical tests and prospective plans separate.
