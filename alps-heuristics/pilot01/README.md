# ALPS pilot 01 – Gaia DR4 to simulated Tianyu events

Python 3.9, numpy 1.24.4, scikit-learn 1.1.1, astropy 6.0.1.
Supply the original Gaia DR4 epoch astrometry VOTables A_epoch.xml and B_epoch.xml
for 2885863400349980288 and 2885863400350524160, respectively. See run.log
for SHA256, coverage and learned trees. No raw observations are redistributed.

    OPENBLAS_NUM_THREADS=1 python3 pilot.py /path/to/tables > reproduced.log

Writes metrics.csv (overwrites in cwd). Optional --diagnostic reproduces
the initial biased setup with outliers on the first selected night and earlier seeds.
Default draws the artifact night independently conditional on the weather mask.
To reproduce just targets, use the saved tree text as a guide only; exact KNN
and thresholds require source data. In run.log the three trees are initial, D, E.
B check means incremental top-period recovery on star B (not arm B).
The tree predicts paired change in period recovery from clipping vs raw.
Features are maximum point energy fraction, maximum absolute residual divided
by median absolute residual + 0.01 in scaled units, and relative top-two gap.
Arm A raw, B 31 nearest source episodes, C manual ratio >8, D random augmentation,
E prioritizes weakest positive-action leaf, F permutes E triggers.
D/E use 400/800 stress cases each, 373 shared. E uses all probe outcomes to
prioritize, so this is not a strictly budget-matched independent falsification.
Five target seeds share a single source training. 10000 null calibration,
6000 null test, 2000 single and 2000 double per seed. Single/double require
correct multiplicity, nights and centers within 2 hours. All simulated events
are observable boxes, not draws from an occurrence population. Metrics are
fractions. roc01 uses test nulls post hoc, unlike recall. Spike/clean are
conditional positive recalls. This pilot does not test autonomous LLM invention.
