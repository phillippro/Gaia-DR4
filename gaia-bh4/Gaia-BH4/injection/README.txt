Gaia BH22 & BH4, 2026-12-19. Read the updated PDF pp.7-13.
Run from injection/ in an extracted copy. Python 3 with numpy pandas scipy matplotlib; g++ for nonlinear fits. Set OPENBLAS_NUM_THREADS=1. Optional Noto CJK fonts for plots.
python sim.py 22 && python sim.py 4
python yearly.py 22 && python yearly.py 4
python summarize.py
python stress.py
g++ -O3 -shared -fPIC qk.cpp -o qk.so
bash runnl.sh
python plot.py
The inputs *_101.npz and *_252.npz come from the joint fit in ../joint/. q columns are described in ../joint/README.txt. Equal chain weights, softmax log ratios within chain. Do not overwrite the previous fit's qk.cpp. The injection version scales only the pericentre advance coefficient, retaining the other terms.
grid*.csv = coarse grid; year*.csv = annual grid. sigma_ms is per usable visit. sn10/50/90 are quantiles of noncentrality, recovered is realized fraction Z>=5, expected averages normal CDF conditional power. e_override=0 always means sample e, never a circular orbit. target: 60% randomized plus greedy phase optimization on a fixed representative orbit. annual: same optimized visits with offsets refit for each season. Null statistics use the same Gaussian draws. Tests share noise and orbital draws across configurations. These are local sensitivity calculations with known covariance, not a blind search.
threshold.csv: Y50 and Y90 first tested seasons at 50/90 percent recovery, Y90_MC from explicit noise draws, blank = not reached within 25 seasons. MC10, p10 and SN10 correspond to 10 seasons.
nl*.csv: trial-level signed statistics for nonlinear vs linear refits. validation.csv: mean passing fractions. stress.csv: independent seasonal design realizations, exponential kernel with timescale 20 days, amplitude red_fraction times white sigma. No telescope-specific weather, integration smearing, tidal precession or GR attribution uncertainty modeled.
