#!/usr/bin/env python3
"""Refit the main, high-mass and zero-background models from sufficient summaries.

Runs one case at a time to keep memory use modest. See Appendix C and README.
"""
import argparse
import json
import math

import numpy as np
from scipy.optimize import minimize
from scipy.special import dawsn, expit, gammaln, logit, logsumexp, ndtri
from scipy.stats import chi2, qmc

from reproduce import check, read

# Index in the original experiment's seed schedule, log2 samples per scramble.
CASES = {"main": (0, 15), "high_mass": (28, 16), "no_background": (14, 14)}


def quantiles(x, w):
    order = np.argsort(x)
    midpoint = np.cumsum(w[order]) - 0.5 * w[order]
    return np.interp([0.025, 0.5, 0.975], midpoint, np.asarray(x)[order]).tolist()


class Model:
    def __init__(self, tag):
        rows = read("model_inputs.csv")
        survey = {r["GaiaDR4"]: r for r in read("host_crossmatch.csv")}
        check(len(rows) == 262 and {r["source_id"] for r in rows} == survey.keys(),
              "Input and survey identifiers disagree")
        hosts = [survey[r["source_id"]] for r in rows]
        self.cls = np.array([["small", "hot", "long"].index(r["Class"]) for r in hosts])
        columns = ["z_Teff", "z_ln_a_R", "z_ln_mass", "z_ln_age", "z_metal", "multi", "missing"]
        z = np.array([[float(r[c]) for c in columns] for r in rows])
        self.X = np.column_stack([np.ones(len(rows)), np.eye(3)[self.cls], z])
        self.multi = z[:, 5]
        self.w = np.array([float(r["prob_high"]) for r in rows])
        self.y = np.array([int(r["observed"]) for r in rows])
        expected = [0 if not int(r["Motion"]) else 3 if not int(r["Window"])
                    else 1 + int(float(r["Shape"]) > math.sin(math.radians(20))) for r in hosts]
        check(np.array_equal(self.y, expected), "Outcome mismatch")
        check(np.all((self.w >= 0) & (self.w <= 1)), "Invalid group probabilities")
        self.ind = np.eye(4)[self.y].T

        def rates(key):
            counts = np.array([[int(r[f"{key}_{j}"]) for j in range(4)] for r in rows])
            check(np.all(counts >= 0) and np.min(counts.sum(axis=1)) > 0, "Invalid trials")
            if key.startswith("main"):
                eff = 1 - counts[:, 0] / counts.sum(axis=1)
                label = "EffHi" if tag == "high_mass" else "Eff"
                check(np.allclose(eff, [float(r[label]) for r in hosts], rtol=0, atol=1e-12),
                      "Inconsistent with Table 3")
            return (counts + 0.125) / (counts.sum(axis=1)[:, None] + 0.5)

        suffix = "_3_10" if tag == "high_mass" else ""
        self.rates = np.array([rates(k) for k in ("null", "disk"+suffix, "main"+suffix)])
        self.cats = np.einsum("ijk,kj->ij", self.rates, self.ind)
        # Index 0:10 baseline, three class offsets and seven host predictors.
        # 11:14 angle effect plus offsets. 15:16 broad component. 17:21 nuisance.
        # Keep the zero-scale coordinates for the original Sobol sequence.
        self.mean = np.zeros(22)
        self.mean[0], self.mean[17] = logit(0.2), logit(0.035)
        self.sd = np.array([1.4, *([0.75]*3), *([0.45]*5), 0.65, 0.5,
                            1.25, *([0.65]*3), 1.6, 1.5, 1.25, 1.5, 1.5, 0.8, 0.0])
        if tag == "no_background":
            self.mean[17] = -80
            self.sd[17:] = 0

    def factors(self, x):
        p = self.mean + np.atleast_2d(x) * self.sd
        baseline = p[:, :11] @ self.X.T
        offset = p[:, 11:12] + p[:, 12 + self.cls]
        t = p[:, 15:16]
        b = p[:, 17:18] + p[:, 20:21] * self.multi
        return (expit(baseline), expit(baseline+offset), expit(t), expit(t+p[:, 16:17]),
                expit(b), expit(p[:, 18:19]), expit(p[:, 19:20]))

    def logp(self, x):
        f0, f1, q0, q1, bg, r, s = self.factors(x)
        noise, disk, iso = self.cats
        other = r * ((1-s)*self.ind[1] + s*self.ind[2]) + (1-r)*self.ind[3]
        low = noise + f0 * ((disk-noise) + q0*(iso-disk))
        high = noise + f1 * ((disk-noise) + q1*(iso-disk))
        like = (1-self.w)*(low+bg*(other-low)) + self.w*(high+bg*(other-high))
        return np.log(np.maximum(like, 1e-280)).sum(axis=1) - 0.5*np.sum(x*x, axis=1)


def proposal(model):
    """Find the mode and inverse curvature in standardized prior coordinates."""
    d = len(model.sd)
    step = np.eye(d) * 1e-4

    def objective(x):
        y = model.logp(np.vstack([x, x+step, x-step]))
        return -y[0], (y[d+1:] - y[1:d+1]) / 2e-4

    result = minimize(objective, np.zeros(d), jac=True, method="BFGS",
                      options={"gtol": 2e-6, "maxiter": 350})
    check(np.linalg.norm(result.jac) < 0.001, "Mode did not converge")
    H = np.stack([(objective(result.x+v)[1] - objective(result.x-v)[1])/0.001
                  for v in np.eye(d) * 0.0005])
    H = 0.5 * (H + H.T)
    return result.x, np.linalg.cholesky(np.linalg.inv(H))


def integrate(model, seed, power):
    mode, L = proposal(model)
    d, nu, scale = len(mode), 16, 1.06
    coords, logweights = [], []
    for block in range(4):
        sobol = qmc.Sobol(d+1, scramble=True, seed=seed + 723*block)
        u = np.clip(sobol.random_base2(power), 1e-10, 1-1e-10)
        e = ndtri(u[:, :-1]) / np.sqrt(chi2.ppf(u[:, -1:], nu)/nu)
        x = mode + scale*e @ L.T
        g = (-0.5*(d+nu)*np.log1p((e*e).sum(axis=1)/nu) + gammaln((d+nu)/2)
             - gammaln(nu/2) - 0.5*d*np.log(nu*np.pi))
        g -= d*np.log(scale) + np.log(np.diag(L)).sum()
        lp = np.concatenate([model.logp(x[i:i+384]) for i in range(0, len(x), 384)])
        coords.append(x)
        logweights.append(lp - 0.5*d*np.log(2*np.pi) - g)
    lw = np.concatenate(logweights)
    weights = np.exp(lw - logsumexp(lw))
    return np.vstack(coords), weights, float(logsumexp(lw) - np.log(len(lw)))


def derived(model, x):
    """Standardized difference, change in isotropic fraction and survivor rank."""
    sigma = np.radians(3)
    cross = 1 - np.sqrt(2)*sigma*dawsn(sigma/np.sqrt(2))
    result = []
    for block in np.array_split(x, (len(x)+1023)//1024):
        f0, f1, q0, q1 = model.factors(block)[:4]
        a, b = f0 @ (1-model.w), f1 @ model.w
        share = b / (a+b)
        dq = (q1-q0)[:, 0]
        rho = 6 * share * (1-share) * dq * (cross-0.5)
        result.append(np.column_stack([f1.mean(1)-f0.mean(1), dq, rho]))
    return np.vstack(result).T


def fit(tag):
    index, power = CASES[tag]
    model = Model(tag)
    x, w, evidence = integrate(model, 433154 + 7123*index, power)
    df, dq, rho = derived(model, x)
    # Use the second stratified sample to reproduce the published occurrence
    # summaries. The first supplied the separate posterior archive.
    rng = np.random.default_rng([433154, index])
    rng.random(8192)
    ix = np.searchsorted(w.cumsum(), (np.arange(8192)+rng.random(8192))/8192)
    result = {"proposals": len(w), "effective": float(1/(w@w)), "log_evidence": evidence,
              "delta_f_points": quantiles(100*df[ix], np.full(len(ix), 1/len(ix))),
              "p_positive": float(np.mean(df[ix] > 0)),
              "delta_q": quantiles(dq, w), "rho": quantiles(rho, w)}
    if tag == "main":
        prior = np.random.default_rng([433154, 1]).normal(size=(32768, len(model.sd)))
        result["prior_rho"] = quantiles(derived(model, prior)[2], np.full(len(prior), 1/len(prior)))
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", choices=["all", *CASES], default="all")
    args = parser.parse_args()
    cases = CASES if args.case == "all" else [args.case]
    print(json.dumps({case: fit(case) for case in cases}, indent=2, allow_nan=False))
