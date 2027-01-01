# A8 continuation and numerical admission — 2026-12-31

## Outcome
Trusted astro access restored via ffeng@211.80.81.93 with StrictHostKeyChecking=yes. The server key matches the existing IP entry; the hostname itself lacks a trusted entry. No SSH verification was disabled.

A8 scientific execution is NOT ADMITTED. The fixed synthetic solver gate passed five cases and stopped on the sixth, an extreme long-period/intercept degeneracy. No real FIT/VAL model was fitted, no scientific RV result or detection threshold was produced, and TEST/embargo arrays remain unopened. The OOF numerical fixtures were not reached. All agents stopped; no A8 job remains running.

## Work completed
- Read the updated October A7 handoff and reports, preserving the newer corrections to the September claims.
- Independent design review produced EXECUTION_DRAFT.md, REVIEW.md and PROTOCOL_CLARIFICATION.md.
- Verified 102 available local source/report text hashes with zero mismatches.
- On n41, verified 38 required remote files against inherited hashes. preflight/REMOTE_INPUTS_V2.json passes. The original preflight failed because DATA.md's existing binding was in archive_sha256 rather than verified_bindings; that failed checker/report is preserved.
- Prepared separate OOF and joint-fit producer sources and an independently authored augmented-SVD reference solver.
- Executed immutable fixture_v1 on n41, nice10, four OpenBLAS threads. The fixture manifest is c8ad2ebaeccd8703009843ae472dd63867f83f60f395361b1f7f96e7b45f19e6.
- Retained an unexecuted harness syntax-error draft; corrected its bracket before freezing/running. No fixture values or tolerances were changed based on numerical outcomes.

## Synthetic result
Five cases pass literal absolute <1e-13 checks:
1. Regular design with unequal exposure weights.
2. Exact orbital/nuisance overlap.
3. Near orbital/nuisance overlap.
4. Deficient spectral feature rank.
5. Zero spectral feature rank.

The sixth, long_period_intercept_overlap, fails. It uses period 10^7 days, far outside the prospective 10–300-day search. Both implementations correctly flag unresolved orbital information, but both still emit finite unstable estimates:
- normalized information condition: oracle 1.4304329324e16; producer 1.5608755781e16;
- maximum prediction difference: 0.12244282074637394 m/s;
- nuisance correction difference: 0.015381303667353768 m/s;
- orbital/intercept coefficient difference: 103774687.69282816 m/s;
- maximum pointwise NLL difference: 0.016721028361453394;
- curvature covariance difference: 9.27489690726125e17.

This is an ill-conditioned-estimation failure, not merely a last-bit miss of the audit tolerance. It is also not evidence of real-data signal absorption or failure over the proposed period range: no real-data fits ran. Root stopped at the first failed fixture as registered, preserving fixture_v1/RESULT.json.

## Exact source and synchronization status
fixture_v1 is a frozen snapshot with the prospective 1e-10 overlap-subspace cutoff applied to a copy of the independent oracle. The original audit_code/oracle.py is retained unchanged and still has its earlier implicit overlap cutoff; do not accidentally execute it as if it incorporated the clarification.

joint_code contains solver.py, driver.py, prepare.py, paired_scoring.py and CONTRACT.md. solver.py was staged remotely and is the fixture-tested source. Remaining driver corrections are still outstanding: metadata preparation must check pre-existing source bindings before reads; all relevant stages must bind PROTOCOL_CLARIFICATION.md; thread pools must be inspected after NumPy loads. Other joint sources are syntax-checked drafts, not admitted executables.

oof_code contains seven Python sources plus README and SOURCE_READY_V1/V2. Local V2 includes clarification-binding changes; remote initially had V1. core.py/folds.py agree between them and were snapshotted for the fixture. No metadata extraction actually ran: no exact cohort/fold manifest or actual retained-fold counts exist yet, and the proposed calendar-clock mapping remains unverified. The report bundle synchronized after shutdown includes current local sources, but that synchronization does not constitute execution admission.

Do not interpret source-readiness records as passed numerical gates. Do not treat the synthetic subset as complete exposure-pair/selector/invalid-input integration coverage.

## Next bounded engineering step
Keep TEST sealed. Before another fixture or scientific fit:
1. Register how rank/condition-invalid candidates are rejected before unstable coefficient/covariance estimation. A sensible proposal is explicit unavailable predictions/NLL for invalid systems while retaining every flagged grid row, with no silent pseudoinverse or runner-up promotion. This changes the current finite-scored-unresolved behavior and must be declared in a new protocol/source version first.
2. Retain the same physical search range, input cohort, fixture parameters and strict numerical tolerance. Preserve fixture_v1 as failed. Independently audit the revised rejection behavior, not just suppress numerical discrepancies.
3. Complete the producer binding/runtime fixes above. Freeze exact revised source sets and an independent audit.
4. Run the complete synthetic suite, including OOF and exposure/paired/selector checks that were not reached in v1.
5. Only after the synthetic gate passes, verify metadata clock mapping and freeze actual folds, input/source manifests and root scientific admission. Reuse completed A7 full-FIT states rather than refitting them.
6. Execute the bounded FIT/VAL comparison and independent replay; no automatic TEST release exists for A8.

Resources were checked live: n41 was idle; n40/n42/n43/n44/n45 were busy. Recheck before future work. Python3.10.4, NumPy2.2.6, SciPy1.15.3, threadpoolctl3.7.0; actual fixture OpenBLAS pool had four threads.
