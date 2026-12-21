Gaia DR4 BH1, BH22, BH4 | 2026-12-19 | conditional local Bayesian analysis
Use a copy. Linux, Python 3.12, g++, numpy scipy astropy pandas emcee. From the extracted root run:
export OPENBLAS_NUM_THREADS=1
python prep.py  # optional, regenerates frozen inputs
g++ -shared -fPIC -O3 -o qk.so qk.cpp
bash multi.sh
bash alt.sh
bash ev.sh
python combine.py
python circular.py 4
python checks.py 1
python checks.py 4
for i in 1 22 4; do python validate.py $i; done
The supplied aN,vN are frozen inputs in case Astropy time conversions change. aN columns BJD_TDB-2458000, scan angle radians, parallax factor AL, AL mas, SE mas, nCCD. vN same time, km/s, km/s, instrument. 0 Gaia. BH22 1 FEROS. BH1 labels in alphabetical order from 1 ESI 2 ESPRESSO 3 FEROS 4 GMOS 5 HIRES 6 MagE 7 TRES 8 XSHOOTER.
Source data: https://gea.esac.esa.int/archive/ ESA Gaia DR4 and DPAC (https://www.cosmos.esa.int/web/gaia-users/credits) EPOCH_ASTROMETRY and EPOCH_PARAMETERS_RVS_SINGLE, DATAMODEL_STANDARD VOTABLE. orbits.csv uses gaiadr4.bh_two_body_orbit for named candidates. bh1.dat https://arxiv.org/abs/2312.05313 Table 3. BH22 values in prep.py from https://arxiv.org/abs/2612.04279 Table D.1. No ground RV for BH4.
credible.csv is the pooled GR conditional posterior. evidence.csv gives lnZ0 and log ratios to null (GR, dyn only, Einstein only, minus and two are simultaneous formal scaling tests), weighted fraction is importance ESS divided by sample count before chain correlation. err is an approximate block MC error on GR log ratio. Never compare absolute lnZ across datasets. Independent ensembles 101/252; 777 is a different selection. allrv intentionally includes rejected RV and is not suitable for inference.
Per-run .npz contains q and ln_ratio for log GR likelihood minus Newtonian log likelihood; use softmax(ln_ratio) as GR weights; corresponding CSV contains transformed samples. q columns: radial period d (BH4 azimuthal), Tp relative to 2458000 (BH4 mean longitude at 2458000 in rad), time eccentricity and omega rad (BH4 e cos omega and e sin omega), K km/s, cos i, node rad, parallax mas, stellar mass solar, ln AL jitter mas, ln Gaia RV jitter km/s, ln ground extra noise km/s (BH1 ESPRESSO only, BH22 FEROS, BH4 unused). BH1 K and omega in q are the apparent coefficients absorbing the Einstein cosine; derived K in CSV is corrected. circular.py integrates two dummy normalized independent uniform dimensions. Independent zero points and linear sky terms marginalized. checks.py 4 uses rounded baseline log evidence difference. No calibration of absolute parallax zero point. These are local mode estimates, not blind search evidences.
