# HAT-P-7 c | Bayesian follow-up, 2026-12-18

User RV and timing inputs plus ESA Gaia DR4 DataLink epoch.raw (CSV), source 2129256395211984000. Credit ESA/Gaia/DPAC. See https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_astrometry/ssec_dm_epoch_astrometry.html . No NSS prior or GOST. Primary mass 1.51 +/- 0.045 solar (Gaussian approximation to Lund et al. https://arxiv.org/abs/1407.7516). Assumed dark secondary, 2.975 mas/au. TCB-TDB neglected for outer orbit. Each AF observation contributes separately with Gaia AL errors and excess noise, using mean visit time for the orbital signal. Fixed inner circular orbit phase, separate RV offsets, free inner amplitude, timing zero and slope. Optional timing quadratic. No dynamical timing, companion flux, activity, or correlated calibration modeling.

New measurements are digitizations from Yang, Su & Winn 2025, ApJ 986,117 https://arxiv.org/abs/2505.07927 Fig 1a, not the authors' machine-readable data. Recreate digit.csv via curl -LsS https://arxiv.org/src/2505.07927 -o arsrc then tar xOf arsrc figures/RV.pdf > rvfig.pdf then python extract.py. Units days and m/s. HIRES_13.csv contains only 13 later epochs. Original time precision ~0.001 day. At 38 overlaps within 0.01 d the median plotted minus user velocity is -34.80 m/s, SD 1.59. Use the plotted error bar plus 4 m/s in quadrature for added RVs. There is no second jitter added to those bars. A shared calibration uncertainty is not propagated. Old RV cuts and error terms in data.py and combine.py. KOA TAP metadata in hires.koa and kpf.koa. Do not interpret raw exposures as RVs.

Reproduce in a clean folder with Python 3.12, numpy, pandas, scipy, matplotlib, dynesty 3.2.0, g++, optionally requests and pymupdf for downloads and re-digitization. Run in order:

    g++ -O3 -ffast-math -shared -fPIC engine.cpp -o engine.so
    python validate.py
    bash launch.sh
    bash extra.sh
    python result.py
    python viz.py
    python prof.py > profiles_new.txt

Python and C++ validation compares chi-square with the direct projected model. Profiles contain fixed MJ, chi-square, log period in years, e, mean anomaly, cos i, node, stellar omega (radians). Local optimizations only. main.txt supplies old starting values.

For fixed log period (uniform 8–1000 yr), e (uniform 0–0.95), mean anomaly and node (uniform in radians), cos i (uniform +/-0.99999), the model is linear in h,k = a1 sin i (cos omega,sin omega) in au. Project data and both columns off the whitened nuisance basis (flat linear priors). Use dynesty for a proposal with Gaussian-integrated likelihood divided by F = squared norm of fitted (h,k) plus trace of its covariance. Draw ten conditional Gaussian amplitude pairs per sample and correct weights by F / [(h²+k²)(1-2m/(3(Mstar+m)))] for log-uniform true mass. Apply 2–800 MJ bounds afterwards. Internal logz is for this proposal, not a model comparison. The three base runs are pooled, 30000 resampled rows in posterior.csv include repeats. Node east from north, positive RV receding, J2017.5. Profiles use Mstar=1.51. 

cases.csv provides 2.5/16/50/84/97.5 percentiles. old = supplied only, pre adds nine HIRES points through 2016, four adds only four from 2018 onward to old, base adds all 13. replace substitutes all non-transit Yang HIRES for old HIRES, wide changes 4 to 12 m/s, drop omits June 2022, floor adds N_visit*0.03² to each AL variance to downweight clustered data, quad allows intrinsic period evolution. noGaia and noTTV effectively remove data by multiplying errors by 1e5. flatM, limitN and betaE reweight mass uniform, upper bound N MJ and Beta(0.867,3.03) eccentricity truncated at 0.95 respectively. Other cases are independent runs with fewer live points. Sparse tails may be noisy. The data do not close the upper mass bound. 
