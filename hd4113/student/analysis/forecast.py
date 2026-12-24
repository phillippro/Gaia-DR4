"""Compare one independent position to the H, L and W posterior predictions.

Dates use JD TDB. Offsets describe C minus A, in mas, positive east and north.
Omit --measurement for an ephemeris. No online archive access is required.
"""
import argparse
import json
import numpy as np
from scipy.special import logsumexp, ndtr
from projection import CASES, FORECAST, load_draws, relative, sky_quantiles


def ellipse(s_e, s_n, corr):
    if not (np.isfinite([s_e, s_n, corr]).all() and min(s_e, s_n)>0 and -1<corr<1):
        raise ValueError("Use positive errors and a correlation strictly between -1 and +1.")
    return np.array([[s_e**2, s_e*s_n*corr], [s_e*s_n*corr, s_n**2]])


def score(draws, position, cov):
    # Gaussian likelihood at each draw, averaged with equal Monte Carlo weights.
    if not np.isfinite(position).all():
        raise ValueError("Nonfinite measured position")
    chol = np.linalg.cholesky(cov)
    residual = np.linalg.solve(chol, (position-draws).T)
    loglike = -0.5*np.sum(residual**2, axis=0)
    total = logsumexp(loglike)
    logp = total-np.log(len(draws))-np.log(2*np.pi)-np.log(np.diag(chol)).sum()
    weights = np.exp(loglike-total)
    delta = position-draws.mean(axis=0)
    variance = cov+np.cov(draws.T)
    distance = np.sqrt(delta @ np.linalg.solve(variance, delta))
    count = float(1./(weights@weights))
    # Heuristic warning. This concentration count is not a chain ESS.
    return dict(log_density_per_mas2=float(logp), effective_weight_count=count,
                distance_in_combined_covariance=float(distance),
                caution=bool(distance>3 or count<100 or weights.max()>.05))


def distinguish(pred, errors=(.2,1.,2.,3.)):
    # Fixed decision rule: choose the nearer coordinate-wise posterior median.
    h,l = [np.median(pred[k],axis=0) for k in ('H','L')]
    sep = np.linalg.norm(h-l)
    if sep<1e-8:
        raise ValueError("Indistinguishable medians")
    u = (h-l)/sep
    mid = (h+l)/2
    result = dict(separation_mas=float(sep), direction_en=u.tolist(), accuracy=[])
    for sigma in errors:
        row=dict(sigma_axis_mas=sigma)
        for k,sign in zip(('H','L'),(1.,-1.)):
            margin = sign*((pred[k]-mid)@u)
            row[k] = float(ndtr(margin/sigma).mean())
        result["accuracy"].append(row)
    return result


def forecast(jd, measurement=None):
    if not np.isfinite(jd) or not 2400000<jd<2600000:
        raise ValueError("Use a Julian date, e.g. 2461632.82719, not an MJD or calendar year.")
    pred={k:relative(load_draws(k),[jd])[:,0] for k in CASES}
    result={"jd_tdb":jd,"latent_positions":{k:sky_quantiles(p) for k,p in pred.items()},
            "H_L_planning":distinguish(pred)}
    if measurement is not None:
        e,n,se,sn,r = measurement
        V = ellipse(se,sn,r)
        result["measurement_en_mas"] = [e,n]
        result["measurement_cov_mas2"] = V.tolist()
        scores={k:score(p,np.array([e,n]),V) for k,p in pred.items()}
        result["measurement_check"] = scores
        if any(scores[k]["caution"] for k in ['H','L']):
            result["warning"]="At least one fit is extrapolating or has too few influential draws. Check calibration and refit. Do not report a precise density ratio."
        else:
            result["log_predictive_density_H_minus_L"]=(
                scores["H"]["log_density_per_mas2"]-scores["L"]["log_density_per_mas2"])
    return result


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--jd",type=float,default=FORECAST)
    p.add_argument("--measurement",type=float,nargs=5,
                   metavar=("E","N","SIGMA_E","SIGMA_N","CORRELATION"))
    a=p.parse_args()
    print(json.dumps(forecast(a.jd,a.measurement),indent=2,allow_nan=False))
