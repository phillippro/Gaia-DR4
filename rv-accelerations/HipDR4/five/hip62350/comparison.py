"""Non-periodic controls for HIP 62350. Only the astrometry.npz design is read.

All entries are natural-log evidence ratios to a fit with no extra motion on
the SAME rows. Position and proper motion, frame and perspective terms,
parallax and the template have exactly the common linear treatment used in
the orbital fit. The residual variance has IG(shape=12.5, scale=12.5) prior
as for the orbital fit, including the Gaussian constraint rows. Additional
sky-vector derivatives have independent, zero-centred normal priors in mas
per yr**order, independent of that variance. A Gaia-local term is set to zero
on Hipparcos scans. It is a diagnostic for a mission-specific polynomial.
"""
from pathlib import Path
from math import factorial
import os
os.environ['OPENBLAS_NUM_THREADS'] = '1'
import numpy as np
import csv
from scipy.special import gammaln, logsumexp, roots_legendre

HERE = Path(__file__).resolve().parent
A = 12.5


def reduced_design(d, gaia):
    na, ng = int(d['na']), int(d['ng'])
    # Keep the final systemic-velocity prior even when discarding Hipparcos
    # and its four prior rows.
    rows = np.r_[0:ng, na+4] if gaia else np.arange(na+5)
    D = d['D'][rows]
    U, s, _ = np.linalg.svd(D, full_matrices=True)
    rank = int(np.sum(s > 1.e-8))
    assert rank == (7 if gaia else 11)
    R = U[:, rank:].T
    y = R @ d['y'][rows]
    if not gaia:
        np.testing.assert_allclose(y@y, d['base']@d['base'], atol=1.e-7, rtol=1.e-10)
    return R, y, d['al'][rows], ng


def integrate(y, X, n):
    # Precision tau=1/variance. At fixed tau, variance after integrating
    # the extra coefficients with unit-normal priors is I/tau + X X.T.
    # X includes the prior standard deviations. Only its nonzero singular
    # values modify the covariance determinant.
    u, s, _ = np.linalg.svd(X, full_matrices=False)
    h = u.T @ y
    residual = y - u@h
    x, w = roots_legendre(n)
    logtau = 5.5*x - 2.5  # [-8, 3] covers gamma tails even under the null
    tau = np.exp(logtau)
    v = tau[:, None]*s**2
    squared = residual@residual + (1./(1.+v))@(h*h)
    shape = A + len(y)/2
    ld = np.log1p(v).sum(axis=1)
    # Includes the log-precision Jacobian. The omitted common normalizing
    # terms cancel against the exact null integral in the same subspace.
    f = shape*logtau - tau*(A + 0.5*squared) - 0.5*ld
    log_null = gammaln(shape) - shape*np.log(A + 0.5*(y@y))
    return logsumexp(f + np.log(5.5*w)) - log_null


def main():
    table = []
    with np.load(HERE/'astrometry.npz') as d:
        for gaia in [False, True]:
            R, y, al, ng = reduced_design(d, gaia)
            mask = 'gaia' if gaia else 'both'
            # The flat-parameter determinant, the IG normalization and
            # other common constants are dropped just as in kepler.cc.
            null = -(A + len(y)/2)*np.log1p((y@y)/(2*A))
            np.testing.assert_allclose(integrate(y, np.empty((len(y), 0)), 256),
                                       0., atol=1.e-8)
            print(f'{mask:5} lnZ0 {null:.5f}  chi2_0 {y@y:.3f}  dof {len(y)}')
            for local in ([False] if gaia else [False, True]):
                for degree in [2, 3, 4]:
                    t = al[:, :1]  # Julian yr from J2017.5
                    sky = al[:, 1:3]  # scan projection predivided by error
                    B = np.column_stack([sky*t**k/factorial(k)
                                         for k in range(2, degree+1)])
                    if local:
                        B[ng:] = 0.
                    B = R@B
                    residual = y - B @ np.linalg.lstsq(B, y, rcond=None)[0]
                    for sd in [0.03, 0.3, 3.0]:
                        lnB = integrate(y, sd*B, 256)
                        np.testing.assert_allclose(lnB, integrate(y, sd*B, 384),
                                                   atol=1.e-7, rtol=0)
                        table.append(dict(data=mask,
                            terms='gaia_local' if local else 'global',
                            degree=degree, sd_per_derivative=sd, dof_null=len(y),
                            chi2_null=y@y, chi2_best=residual@residual,
                            lnZ_null=null, lnZ=null+lnB, lnB_null=lnB))
                    print(table[-1]['terms'], degree,
                          np.round([z['lnB_null'] for z in table[-3:]], 3))
    with (HERE/'comparison.csv').open('w', newline='') as f:
        out = csv.DictWriter(f, fieldnames=list(table[0]))
        out.writeheader()
        out.writerows(table)


if __name__ == '__main__':
    main()
