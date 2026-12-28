# Normalized angular momentum deficit of CLS giant pairs

[12-page English report](Solar_angular_momentum.pdf) · [AMD analysis](amd/) · [Selection-corrected ranks](amd/ranks.csv) · [Individual refits](amd/refits.csv)

The estimated share of true pairs with normalized AMD as small as Jupiter and Saturn is 8.1% (95% credible interval 0.7–35.1%) in the 192 solar-mass targets. The 489-target analysis gives 8.2% (1.2–30.6%). The inference is conditional on the observing schedules, prior for orbital poles, and the 0.25–13 Jupiter mass and 1–12 au window. Three detected solar-mass pairs and seven pairs overall constrain the result. Read the HD 141399 and simulation checks on pages 3–4 before interpreting the rank.

# Joint distribution of giant-planet architecture

[Joint analysis and validation](joint/) · [Updated English PDF](Solar_angular_momentum.pdf) · [Posterior summaries](joint/posterior.csv)

The 1–12 au analysis includes both Jupiter and Saturn. Among modeled giant-planet hosts the corrected median fraction with no larger summed orbital j and no higher maximum eccentricity is 4.7% (95% interval 0.26–17.7%). Three observed pairs provide insufficient information to estimate the fraction aligned within 1.25°. See the 400 simulated surveys and the separate 98,304 Jupiter–Saturn injections before interpreting any four-cut result.

## Original 1–8 au study


[English report](Solar_angular_momentum.pdf) · [Population estimates](ranks.csv) · [Eight-planet controls](solar8.csv) · [Mock survey checks](checks.csv)

Among systems with at least one 0.3–13 Jupiter mass planet in 1–8 au (upper limits excluded), the estimated share below Jupiter's specific orbital angular momentum is **35.1% (95% credible interval 17.9–54.4%)** for the 192 retained stars of 0.90–1.10 solar masses. Only Jupiter qualifies in our system. The population is conditional on the California Legacy Survey (CLS) selection and observing history. This analysis cannot estimate the rank of the complete eight-planet budget or the completeness of the NSS/OpenOrbit catalogues.

## Reproduce

Use a working copy of this repository on Linux with Python 3.12 and the [shared inputs](../earth-jupiter/README.md). The input revision is a9dba469a1894eb4ff2819ce8ba5788124538b30. See that directory for data citations, identity checks, raw scan reconstruction and the fixed and floating orbital fits. Credit ESA/Gaia/DPAC, ESA Hipparcos and Rosenthal et al. (2021). Input tables and shared modules elsewhere in this repository are required. No network calls after installing packages.

    cd gold/angular-momentum
    python -m pip install -r ../earth-jupiter/requirements.txt
    python experiment.py
    python solar8.py
    python infer.py
    python check.py
    python report.py

The first two scripts use six forked processes. Rebuilding overwrites generated results. The intermediate sim.parquet is regenerated locally and omitted from Git. The PDF renderer uses Linux DejaVu Sans and contains fixed prose and tables for this release. Review values manually before reusing it for other runs.

## Audit

* observations.csv contains new period checks, names and counts. Read name and source_id as strings. hosts.csv lists selected signals with a retained column to exclude HD 33636 (Bean et al. 2007, https://arxiv.org/abs/0705.1861). For floating fits only the median axis, eccentricity and three mass quantiles replace the initial table values. Remaining diagnostics describe the original fit. Multiple rows per host contribute a scalar sum.
* experiment.py reuses the shared schedules, residuals, noise generator and search. The states per star are 0 noise, 1 and 2 independent single draws, 3 ordered pairs, 4 Jupiter plus Saturn. Recovery is a bit mask, with bits 1 and 2 for planets one and two. solar8.csv has the same mask convention for Jupiter and Saturn. A prefix of rv selects the RV screen. The eight-planet control fixes the stellar mass at one solar mass, retains the actual parallax and assumes independent two-body reflex contributions.
* response.npz contains names, mask solar, observed outcome and response[star,true,observed]. Labels in both dimensions are 0 none, 1 single low, 2 single high, 3 pair low, 4 pair high. Low means below Jupiter. A quick observed-count check is numpy.bincount(file['outcome'][file['solar']]) = [166,7,16,0,3]. No-trigger and unassociated outcomes enter the zero class. The model assumes correct vetting, perfect mass classification and no recovery of an absent planet. Eight raw triggers on 164 solar comparison stars without eligible templates warrant follow-up.
* infer.py uses h for host fraction, b for pair fraction among hosts, l and r for conditional low fractions among singles and pairs. With independent uniform priors the target rank is (1-b)l+br. Sobol proposals use Beta(3,15) and Beta(1,2) for h and b, with reciprocal density weights. early applies the inherited early bright flag. RV screen retains joint mass fits. Tilt weights multiply each planet's mass to power ±0.5. Input m16/m84 checks shift all masses coherently. The separate eight-planet threshold retains truncated comparison systems.
* check.py splits injection rows by parity within each state. Empty conditional rows in split tests only use the pooled response in that class. The main matrix requires nonempty rows. Mock surveys use 4096 quadrature points and impose the same below-threshold fraction for singles and pairs. Conditional coverage does not test misspecification, stellar contamination or catalogue selection.
