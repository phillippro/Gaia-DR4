# Current project conclusions — 2027-01-01

This synthesis records existing evidence; it introduces no new fit, evaluation, detection threshold or model promotion. The latest execution evidence is the 2026-12-31 A8 checkpoint.

## Main conclusion

Spectral line-shape information can reduce activity-contaminated radial-velocity scatter. The central unresolved issue is whether a learned correction preserves an unknown small planetary signal when the entire adaptive procedure is refitted. Lower scatter and Doppler-insensitive inputs do not establish that property.

The present results support modelling spectra before collapsing them to a single RV. They do not yet establish a universally planet-preserving correction or reliable generalization from the Sun to other stars.

## What has been demonstrated

The historical HARPS-N decade supervised network reached approximately 0.94 m/s daily truth-subtracted residual scatter. Historical baseline values depend on selection and are not a matched comparison to the NEID sample below. Interpret this under its particular data selection and validation/calibration protocol, with the qualifications in the original handoff and referee annotations (see [provenance](PROVENANCE.md)). It is not a replacement for full-refit preservation testing or a universal detection limit.

The more recent [A7 experiment](reports/A7_FINAL.md) concerns a separate NEID solar development sample: 193 FIT and 39 VAL nights, 410 lines and 16 coadded derivative features. Its direct supervised correction improves VAL scatter from 1.561252 to 1.224079 m/s, approximately 22%. However, its full-refit VAL signed response to a 25.3-day, 0.20 m/s intervention is 0.868064, with quadrature +0.067716. This fails the registered sine-gain interval [0.9,1.1].

A genuine target-only refit gives gain 0.867798, while a frozen CONTROL readout gives 1.000316. Those paired comparisons identify supervised-target dependence as the dominant measured distortion pathway in this bounded experiment. They do not identify every physical activity or instrumental component.

Both registered A7 families fail the preservation gate and neither advances to TEST. Some other completed experiments preserved interventions without improving the RVs. Thus preservation and scatter improvement are separate requirements; neither alone demonstrates detection.

## Claims that must remain qualified or withdrawn

- The [E3 admissibility audit](reports/E3_CORRECTION.md) withdrew unrestricted “label-free” status. Solar RV-minus-DE430 labels calibrated simulator physics and thereby influenced synthetic training. Target combination coefficients also required independent refitting under injection; historical frozen-coefficient tests did not exercise the whole fitted procedure. Fixed 398.9/378.1-day protecting sinusoids were solar-period-informed, not a free period search.
- Transfer between HARPS-N and NEID observes the same Sun; it does not demonstrate transfer to an unseen star.
- The tested direct solar corrections did not improve the [tau Ceti benchmark](reports/E4_DRIFT.md); some amplified annual structure. The [independent-star drift follow-up](reports/E4_DRIFT.md) also failed its held-out shape-energy test (ratio 1.02360, where improvement requires <1). This rejects that particular correction, not all possible instrumental calibration or stellar transfer.
- The formal covariance-based amplitude limits and counts of noise models supporting a peak are not interchangeable with empirically calibrated blind-detection significance. Consult the latest table annotations and span-dependent validity masks before using historical figures.
- The original 224.7-day recovery and early “planet-safe by construction” statements should not be repeated without the subsequent audit/refit qualifications.

## A8 engineering status, distinct from science results

[A8](reports/A8_STATUS.md) prepares blocked prediction and joint orbital/nuisance estimation. Its 38 required remote input hashes passed. On n41, five synthetic joint cases passed strict comparison to an independently implemented reference: regular unequal weights, exact orbital/nuisance overlap, near overlap, deficient feature rank and zero feature rank.

The sixth fixture, a 10^7-day orbit nearly indistinguishable from an intercept, failed. Both solvers correctly flagged unresolved information (condition about 1.5e16), yet returned finite unstable estimates. Maximum prediction disagreement was 0.1224428207 m/s. This lies outside the proposed 10–300-day search and supplies no real-data performance result. The failure is retained; numerical tolerance was not relaxed.

Scientific execution remains not admitted. OOF numerical cases were not reached, exact real fold metadata have not been produced, and no A8 real-data fits or TEST/embargo reads occurred. All A8 agents/jobs were stopped at the last checkpoint.

## Next action

Before scientific execution, specify how unresolved candidates are rejected before unstable coefficient/covariance estimation, record that behavior in a new protocol/source version, complete source-binding/runtime fixes, and pass the full independent synthetic suite. Then verify the metadata clock, freeze the actual folds and run the bounded FIT/VAL comparison. Reuse completed A7 states; preserve all failed evidence. Joint candidate-orbit fitting is a search-conditioned estimator, not automatically a planet-safe cleaned-RV series.

The project is currently at this verification stage. It has demonstrated useful spectral information, but has not established the complete combination of activity suppression, full-refit preservation and unseen-star generalization.

This is a documentation snapshot, not a runnable release. Referenced scientific arrays, code, full provenance manifests and historical handoff remain in the original workspace; see [package provenance and restart instructions](PROVENANCE.md).
