HAT-P-7 pilot, 19 Dec 2026. CPU reproducibility: Python 3.12, numpy pandas matplotlib rebound 4.6.0 reboundx 4.6.2. Use OPENBLAS_NUM_THREADS=1. 
The 96 resampled candidate conditions in draws.csv are sufficient to run all cases. k = zero-based row. source indexes the previous weighted.csv.gz (not enclosed); draw.py is optional for fresh draws from ../joint/weighted.csv.gz. We sampled with replacement by weight from non-KPF runs only. The table contains the previous fitted quantities along with random orientations and phases. M, node and inc from the observed orbit are not used as primordial elements. The reference plane is the initial planet, c is tilted by 10 deg with random node; the old stellar omega + pi is reused as a relative angle in this new frame. This is not a posterior reconstruction of primordial geometry. Randomized mean anomalies, angles are radians except IB and inc. B adopted 0.15 solar masses, 730 au, e=.7, uniform IB=40..140 degrees relative to planet, without conditioning on present projected PA. Yang et al. 2025, https://arxiv.org/abs/2505.07927 .
Run scripts from this directory; use new output folders to preserve current results. Bash commands:
python run.py pilot $(seq -s, 0 31) 10000 20 1e-9
python run.py long 32,33,49,35 500000 40 1e-8
python fast.py uniform $(seq -s, 0 31) 1000000 .15 6
python fast.py screening 32,33,49,35,1,18,31,22 2000000 .1 4
python half.py half 1,4,8,14,20,22,27,31 1000000 .075 3
python bridge.py followA $(seq -s, 0 15) 20000 10 1e-8
python bridge.py followB $(seq -s, 16 31) 20000 10 1e-8
python check.py recheck 12,20 20000 10 1e-8
python extend.py extended 12,20,31,1 32000 10 1e-8
python metrics.py
python plot.py
Summary files result.csv and t{k}_{B}.csv sampled histories (not every step). Fields years, au, degrees. B=1 with outer companion. Status lost = d>100 au and osculating unbound relative to star, wide = d>100 but osculating bound. Encounter = unspecified pair within distance threshold. Disrupted = planet-star distance below 2 Rp(M*/mp)^(1/3), including potential impact. HJ = instantaneous a<0.1 and e<0.1. Bound = time limit reached, not long-term stability. The direct integrations use IAS15, gr, tides_spin with constant tau=1/(2 n_initial Q), stellar and planetary dimensionless inertia 0.08 and 0.25. Jacobi elements. Sampled extrema may miss excursions. Very high eccentricities after scattering should not be interpreted as secular.
uniform/ screening/ half/ are Newtonian WHFast diagnostics only. First trigger at checks every 200 years if e_b>.55, |a_b-3|>.5, q_c<7 or relative energy error>.003. Early exits censor all subsequent statistics. screening is targeted, not independent of uniform. The subset with initial q_c>10 is exploratory. q_c is c periastron, not b periastron.
Follow-up branches only apply to triggers after 10000 yr. Reintegrate from start with WHFast, then restart Cartesian state using IAS15 plus REBOUNDx for another 20 kyr or terminal event. Reject profiles with excessive energy drift or already extreme at switch. No spin evolution before switch; spins initialized along original z. Follow-up cannot be pooled with direct samples for population rates. Changes of step size also change switch time and trajectory; this is a pipeline sensitivity test, not a convergence proof. Re-run multiple phases and use uninterrupted direct integrations for physical inference. In bridge output ecmin, ecmax and qcmin include initial c plus post-switch data only. For trajectories refer to uniform before switch and follow after.
Additional direct checks:
python direct.py direct12 12 46000 10 1e-8
python verify.py verify 20,31 820000 20 1e-8
python compare.py  # build paired.csv before running plot.py
