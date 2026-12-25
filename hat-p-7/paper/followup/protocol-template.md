# HAT-P-7 follow-up protocol

**Proposed design for a new study.** Copy this file to a new study directory, fill every decision and record a dated commit before inspecting production outcomes. Existing pilot results informed these suggestions. The present template records no approval, preregistration or new calculation.

Study ID / UTC date / lead / reviewer / base commit / compute approval reference

## Scientific contrast

1. Name one primary population, one endpoint, one time horizon and one effect size worth resolving. Suggested question — does adding B increase loss by 2 Myr in a separately defined, initially viable population? State how that population is defined before integrating. Do not select on survival in a future control branch.
2. Define the paired difference as the mean of the within-draw phase averages of (with B − without B). State the level of the confidence interval, precision goal, direction of the test and how multiple tests are handled. Record the independent unit, number of draws, phases per draw, random seeds and stopping rule. Save source row IDs and all sampled elements.
3. List secondary endpoints. Distinguish loss by disruption, loss by escape, first entry, residence duration, occupancy at fixed ages, retrograde occupancy, and joint agreement in period and true obliquity. Give numerical thresholds, time sampling, lagged order and event priority. Hold the denominator fixed. Label exploratory searches.

## Controls and physics

| Design choice | Value to freeze before the run |
| --- | --- |
| Initial population | Published fiducial, independent synthetic population or revised observational library. Give source hashes, priors, rejection rules, birth epoch, and treatment of repeated posterior samples. |
| Inner system | Masses, radii, initial b orbit, orientation relative to c, stellar and planetary spin vectors, moment of inertia, Love numbers, secular evolution. |
| Wide orbit | Projection constraints, priors on semimajor axis, eccentricity, inclination variable and reference plane, node, argument and anomalies. Record the isotropic control. |
| Paired branch | Same inner Jacobi states, phases, tidal constants and integration clock. Independently recover relative vectors and check center-of-mass shifts. Change only B. |
| Controls | Remove c. Collapse A and b to their combined mass to measure feedback. Match the published fiducial setup before changing masses, inclinations or force law. |
| Forces | Library and compiler versions, units, central or all-mass 1PN, lag law, normalization frequency and conversion of Q, spin evolution, disruption and mass-transfer prescription. |
| Numerical tests | Tolerance grid, close-approach handling, accepted-step events, comparison operator at equality, compact continuation checks, guard thresholds and direct returns. |
| Horizons | Main age, secondary ages and maximal follow-up. Define treatment of unresolved cases, restarts, censoring and conflicting continuation labels. |

## Precision and resource estimate

Use [precision.py](precision.py) for a preliminary cost-free calculation with independent pairs. For repeated phases estimate the variance of **draw means** in an independent pilot. Do not reuse the same frames or trajectories as independent units. Include enough independent draws for the rare event question if it remains a primary aim.

| Cost class | Pilot n | Median core-h | Upper planning core-h | Expected count | Reserved core-h |
| --- | --- | --- | --- | --- | --- |
| Early terminal event | | | | | |
| Intact system to common age | | | | | |
| Post-entry overlap and two continuations | | | | | |
| Accuracy controls and direct returns | | | | | |
| Failed tasks, retries and fixed overhead | | | | | |

Compute the sum of reserved core-hours, the wall-clock distribution and storage. Record the cap, funding owner, live queue and site constraints and the approved stop rule. Use the applicable cluster documentation on the date of any approved submission. No jobs are launched by these templates.

## Falsification and release

- Which result would change the interpretation? Assess sensitivity to the sampling distribution, mass-loss treatment, tidal prescription and exposure time. For escapes, independently verify every terminal energy, motion direction, distance and closest approach.
- Specify the procedure if a target age cannot be reached. Report worst-case bounds for every unresolved branch and sampling intervals separately. Preserve discordant outcomes.
- Define pilot exclusions, test fixtures, input and output schemas, archive paths and checksum policy. Record actual use including failed tasks. Keep credentials, personal directories, live scheduler identifiers and restricted observations private.
- Define the blinded analysis before opening the results. Name the reviewer, planned tables, analysis script, validation tolerances, data rights, code licenses, acknowledgments and DOI plan. Keep all deviations dated and explain the reason.

## Dated amendments

| UTC | Author | Observed results already available | Change | Reason | Effect on claims |
| --- | --- | --- | --- | --- | --- |
