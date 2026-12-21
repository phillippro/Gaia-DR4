# GJ 710 • 18 December 2026

## Reproduce on Linux
Use Python 3 with NumPy, SciPy, Matplotlib and a C++ compiler with OpenMP. Run inside bayes. To reconstruct nightly.csv the original RVs and fit.py from the fixed-period analysis are in inputs. Run that file in inputs with a copy of EPOCH_ASTROMETRY. Units are BJD, m/s, m/s, instrument index, exposure count and PFS H alpha. Order is PFS, APF, HARPS pre/post, SEIMEI, NEID. Each group separated by >0.5 day within instrument was averaged with inverse variance weights.

    export OPENBLAS_NUM_THREADS=1
    python prepare.py
    g++ -O3 -ffast-math -shared -fPIC -fopenmp model.cpp -o model.so
    python run.py 1 4 2000 > log
    python -c 'from run import sample; [sample(j,40+j,5000) for j in [0,1,2,4]]' > log2
    python detect.py > detect.txt
    python sim.py
    python summary.py

## Interpretation
Use evidence.csv for local model comparisons. Bands 0 through 5 correspond to no planet, 110–137, 180–225, 580–730, 30–41 and 730–10957 days. All are separate one-companion hypotheses. Reported ln BF is relative to band 0, computed by averaging evidences across repeats. sd_logZ is scatter across runs for that model. The short band has poor repeatability. The signal bands were informed by this dataset. Results are exploratory. There is no global discovery odds calculation. Constants shared by models are omitted from log Z.

The tempering SMC uses unit-cube differential proposals with reflected boundaries. b{band}_{seed}.npy stores resampled particles. Columns 0–5 jitter, 6–8 exponential covariance amplitudes for PFS, APF, NEID (log uniform 0.1–20 m/s), 9 common decorrelation time (log uniform 0.5–200 d), 10 period (log uniform by band), 11 K (density proportional to 1/(K+0.2) over 0–20 m/s), 12 eccentricity (0.8 times Beta(1,3)), 13 mean anomaly at BJD 2458700, 14 stellar argument of pericenter, 15 cos i, 16 sky rotation. Angles uniform in radians, cos i uniform. Orbital columns are dummy under null. Offsets have common improper flat priors that cancel, slope has Gaussian sigma 3 m/s/yr. RV noise is integrated using a Kalman filter. Uniform K sensitivity is posterior reweighting. Long-band K cap limits the evidence model. Completeness is independently calculated for the listed masses.

ESA Gaia DR4 (ESA/Gaia/DPAC, source 4270814637616488064, DataLink EPOCH_ASTROMETRY) and Hipparcos new reduction HIP 89825 (van Leeuwen 2007, VizieR I/311/hip2). Gaia transit errors set to 32.2 microarcsec, Hipparcos position at 1991.25 approximated by a single epoch with 1 mas added in quadrature per coordinate. No Hipparcos IAD, mission averaging or cross-catalog frame fit. Five linear astrometric terms projected out. Parallax for reflex scale fixed at 52.39 mas. Dark companion assumed. OU RV noise is a phenomenological alternative to stellar activity. No activity GP or multi-planet fit.

detect.py uses an independent six-coefficient circular periodogram (2 RV + 4 AL), with free trend and offsets, fixed RV null median noise, projected five-parameter astrometry. A relaxed search allows unrelated amplitudes. It scans 181 periods and compares the maximum improvement to the 99th percentile of 10,000 Gaussian nulls. detect.txt gives hip flag, peak days, observed statistic, threshold and nominal global FAP. recovery.csv uses 1000 random orientations and phases per cell and coherent physical circular injections added to actual data, assuming 0.595 solar masses. sim.py repeats with Gaussian noise replacing actual residuals. Last column counts trials passing threshold AND recovering period within 25%, divided by all trials. No refit of hyperparameters. These are sensitivities at sampled periods, not posterior exclusions. The 1% threshold is conditional on assumed noise. Actual noise correlations, eccentricity and unseen companions may change completeness.
