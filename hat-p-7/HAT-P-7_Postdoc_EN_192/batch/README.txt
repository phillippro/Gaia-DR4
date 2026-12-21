HAT-P-7 | 24 systems x 4 phases x 2 branches
Work in an extracted copy, from batch/, with the versions in ../requirements.txt.
The supplied main/ folder contains completed output. No integration is needed to audit it.
 export OPENBLAS_NUM_THREADS=1
 python windows.py
 python analyse.py
 python figures.py
To regenerate in a fresh copy, keep a backup. Scripts overwrite files in their output directories.
 python draw.py
 python screen.py main .125
 python tidal.py main .125
 python half.py
 python check.py ref 27
 python check.py ref2 35
 python check.py ref3 178 182 37
Then repeat the audit commands and compare outcome distributions. Roundoff, build, CPU, architecture
and libraries can affect chaotic paths. Do not use truncated CSV files as simulation restarts.

ic.csv has 96 rows. j = 8*(id-50) + 2*phase + B. id is the zero-based row in ../cascade/draws.csv.
source indexes the prior posterior table as loaded by ../cascade/draw.py. Each system has equal weight
because the parent sample was already resampled with weights. Seed 1921219 replaces the mean anomalies.
Stellar masses are solar, mass of c is in Jupiter masses, angles used by start() are radians except IB
(degrees). Times are Julian years, distances au. The frame is the initial planet plane.
main/screen.csv shows the branch, trigger and last accepted output t0. main/s{j}.npy columns are
yr, a_b, e_b, a_c, e_c, q_c, absolute fractional energy drift. The triggering state is discarded.
main/tidal.csv contains one row for each IAS15 branch. i{j}.csv is a thinned diagnostic history.
Time steps are adaptive. A target output may be overshot by one step. Times are actual output times.
q means osculating pericentre. Mutual inclination and stellar obliquity are degrees. Each pair's members
start identically in inner Jacobi coordinates. Spin is initialized on switching, not evolved in WHFast.
The half folder contains an independent half-step Newtonian screen only. ref folders are selected
continuous IAS15 tests of the same j, never additional independent systems.
outcomes.csv merges both stages. Screen-only rows lack spin and direct encounter metrics. emax/qmin
refer to sampled bound b states. Values -1 for compact/HJ mean the threshold was never recorded before
termination. For the encounter column in tidal.csv use body numbers 0=A, 1=b, 2=c, 3=B. Exit at 100 au
refers to the b-A separation. 'lost' is osculating escape from A, not necessarily from the full system.
tests.csv contains counts, paired difference in percentage points, bootstrap interval, exact sign-flip p,
and leave-one-system-out range. Matched secondary tests use only the earlier of the two last accepted
WHFast outputs. See main/windows.csv and half/windows.csv. Threshold crossings may be missed between
samples. No entry in these tables constitutes a measurement of survival to the system age.
The optional command python fixed.py forces the old handover times at half step. Discard rows with drift_half above 1e-4 as physical states. This comparison is diagnostic only.
After analyse.py, python verify.py checks event IDs, histories, screen limits and the primary test independently.
