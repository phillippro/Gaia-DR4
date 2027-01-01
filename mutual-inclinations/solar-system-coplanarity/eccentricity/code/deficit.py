"""Recompute the J2000 deficit percentile for the primary trend fits.

The sparse grid used to score each star is separate from this continuous
integration over a new pair. The reference and test pair both have the
Solar partition of circular angular momentum. The two eccentricities share
one mixture component per pair.
"""
from functools import lru_cache
import argparse
import numpy as np
from scipy.special import expit, roots_legendre, softmax

import orbits as o
from compare import read, one, reference
from inference import CASES, MODELS, load_bank, solve

SOLAR = reference()


@lru_cache(None)
def rule(order):
    r, w = roots_legendre(order)
    return .25*np.pi*(1+r), .25*np.pi*w


def region(threshold, weight, order=32):
    """Jacobian and tilt cutoff inside the eccentricity-only quarter ellipse."""
    if not 0 < weight < 1 or not 0 < threshold < (1.-np.sqrt(1.-o.CAP**2))*min(weight,1.-weight):
        raise ValueError("Only a quarter ellipse inside both eccentricity limits is supported")
    r, w = rule(order)
    t = np.repeat(r, 2*order)
    # Split the azimuthal integral where the identity of max(e1,e2) changes.
    cut = np.arccos(np.sqrt(weight))
    h = np.pi/2-cut
    phi = np.tile(np.r_[r*cut, r*h+np.pi*cut/2]*2/np.pi, order)
    area = (w[:,None]*np.r_[w*cut,w*h][None,:]*2/np.pi).ravel()
    u = np.sqrt(threshold/weight)*np.sin(t)*np.cos(phi)
    v = np.sqrt(threshold/(1-weight))*np.sin(t)*np.sin(phi)
    mass = area*threshold*np.sin(t)*np.cos(t)/np.sqrt(weight*(1-weight))
    numerator = threshold*np.cos(t)**2*(2-threshold*(1+np.sin(t)**2))
    denom = 4*weight*(1-weight)*(1-u**2)*(1-v**2)
    tilt = 2*np.arcsin(np.sqrt(np.clip(numerator/denom,0,1)))/o.RAD
    a = np.stack((u,v),axis=1)
    ecc = a*np.sqrt(2-a**2)
    jacobian = np.prod(2*(1-a**2)/np.sqrt(2-a**2),axis=1)
    return ecc, tilt, mass*jacobian/o.CAP**2


def probability(par, coplanar=False, order=32):
    """Probability for each set of parameters of the fitted population."""
    if par.model.prior != "shared" or par.model.predictor != "maximum" or par.model.trigger:
        raise ValueError("This integral is defined for the shared maximum-e model")
    threshold = SOLAR["eccentricity" if coplanar else "total"]
    e, tilt, area = region(threshold, SOLAR["weight"], order)
    basis = (o.ecc_ratios(e)*area[:,None]).T
    if coplanar:
        return par.w @ basis.sum(axis=1)
    x = e.max(axis=1)
    out = np.empty(len(par))
    step = max(4,160000//len(x))
    for start in range(0,len(par),step):
        sl = slice(start,start+step)
        part = par.sub(sl)
        latent = expit(part.a[:,None]+part.b[:,None]*((x-par.model.anchor)/.2))
        if par.model.law:
            cold, hot = (v[:,None] for v in o.scale(part.s).T)
            cdf = ((1-latent)*o.fisher_cdf(tilt,cold)
                   + latent*o.fisher_cdf(tilt,hot))
        else:
            cdf = o.half_cdf(tilt,o.scale(latent))
        out[sl] = np.sum(cdf*(part.w @ basis),axis=1)
    if not np.all((out>=0)&(out<=1)):
        raise ArithmeticError("Invalid integrated probability")
    return out


def resample(fit):
    """1,536 strata per independently scrambled replicate with original masses."""
    n = 1536
    rng = np.random.default_rng(3691171+fit.spec.law)
    points = []
    for r in fit.eps:
        cdf = np.cumsum(softmax(r["lw"]))
        cdf[-1] = 1.
        ix = np.searchsorted(cdf, (np.arange(n)+rng.random(n))/n)
        points.append(r["z"][ix])
    return np.vstack(points), softmax(fit.logs)


def estimates(law, fit=None):
    spec = CASES["checked"].spec(law)
    if fit is not None:
        if fit.spec != spec:
            raise ValueError("Unexpected population model")
        z, mass = resample(fit)
    else:
        with np.load(o.IN/("population_"+MODELS[law]+".npz"), allow_pickle=False) as a:
            z, mass = a["coordinates"], a["mass"]
    if z.shape != (8*1536, spec.dim) or mass.shape != (8,) or np.any(mass<=0):
        raise ValueError("Unexpected population sample")
    np.testing.assert_allclose(mass.sum(),1.,rtol=0.,atol=2.e-12)
    return spec.transform(z), np.repeat(mass/1536,1536)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--from-fit",action="store_true",
                        help="Start from the primary fits, computing them if absent")
    args = parser.parse_args()
    for law in (1,0):
        full = solve("checked",law,load_bank(CASES["checked"]))[0] if args.from_fit else None
        population, w = estimates(law,full)
        f = probability(population)
        values = o.prob_quant(f,w)
        stored = one(read("total_deficit"),case="checked",source="trend",epoch="J2000",
                     statistic="solar_weight",model=MODELS[law])
        target = np.array([float(stored[k]) for k in ("lo","median","hi")])
        print(MODELS[law], "2.5%, 50%, 97.5% quantiles", values,
              "maximum difference", np.max(abs(values-target)))
        if not args.from_fit:
            np.testing.assert_allclose(values,target,rtol=0.,atol=5.e-9)
        if args.from_fit:
            # The counterfactual uses every weighted point of the full posterior.
            cf = o.prob_quant(probability(full.params, coplanar=True),full.weights)
            print("Coplanar counterfactual", cf)


if __name__ == "__main__":
    main()
