"""Stress tests for the optical partition and the thermal interpretation of W2.

The first check uses observed visits rather than exact simultaneity with WISE.
The second computes a necessary condition on the *late* non-dust W2 flux.
All envelopes vary inputs one can specify. They are not confidence intervals.
"""
from itertools import product

import numpy as np
from scipy.optimize import linprog

from measure import DA, read, result, save
from delays import colors, obs
from thermal import D0, R0, pub, radius, unit


def pairs():
    dates = read('clock').query('name==@DA and source=="forced" and band=="W1"').iloc[0]
    rp = read('rp_spectra').query('name==@DA')
    by_model = result('partition').query('interval=="rise"')
    rows, sensitivity = [], []
    for fit in by_model.itertuples():
        x = rp.loc[rp.model == fit.lab].sort_values('t')
        visits = []
        for _, g in x.groupby((x.t.diff() > 1.).cumsum()):
            N = len(g)
            G = g.g.to_numpy() * 1.e3
            eG = max(1.e3 * np.linalg.norm(g.eg)/N, np.std(G, ddof=1)/N**.5 if N>1 else 0.)
            visits.append([g.t.mean(), G.mean(), fit.rate*g.line.mean(),
                           eG, fit.rate*np.linalg.norm(g.el)/N])
        visits = np.array(visits)
        if fit.lab == 'reference':
            orig = result('paired_rp_visits')[['t','G','blend','eg','eblend']]
            np.testing.assert_allclose(visits, orig, rtol=2.e-9)
        j, k = np.searchsorted(visits[:,0], [dates.a, dates.b])
        assert 0 < j < k-1 and k < len(visits)
        local = []
        # For any common nonnegative interpolation weights within each bracket,
        # the ratio is a weighted average of the four corner ratios with weights
        # proportional to (G_i-G_j). Positive denominators are essential.
        for i1, i2 in product([j-1,j],[k-1,k]):
            a, ga, la, ea, sa = visits[i1]
            b, gb, lb, eb, sb = visits[i2]
            dg, dl = ga-gb, la-lb
            assert dg>0.
            share = dl/dg
            error = np.hypot(np.hypot(sa,sb), share*np.hypot(ea,eb))/dg
            local.append(share)
            rows.append(dict(lab=fit.lab, a=dates.a, b=dates.b, first=a, last=b,
                             Ga=ga, Gb=gb, La=la, Lb=lb, drop=dg,
                             share=share, error_linear=error, rest_share=1.-share,
                             eGa=ea,eGb=eb,eLa=sa,eLb=sb))
            # Stress test only. Each rate may move independently within a box.
            # First allow a signed shift in quoted errors, then a multiplicative
            # calibration offset. Extremize over both signs, even for a negative
            # line estimate. No probability distribution is assigned to a box.
            val = np.array([ga,gb,la,lb])
            err = np.array([ea,eb,sa,sb])
            for n, mag in product([0,1,2], [0.,.03,.05,.10]):
                scale = 10.**(.4*mag)
                candidates = np.stack([(val+s*n*err)*fac for s,fac in
                                       product([-1.,1.],[scale,1./scale])])
                lo,hi = candidates.min(axis=0),candidates.max(axis=0)
                min_g = lo[0]-hi[1]
                max_g = hi[0]-lo[1]
                max_l = hi[2]-lo[3]
                assert min_g>0.
                worst = max_l/(min_g if max_l>=0. else max_g)
                assert worst>=share-1.e-12
                sensitivity.append(dict(lab=fit.lab,first=a,last=b,nerr=n,mag=mag,
                                        G_drop_min=min_g,G_drop_max=max_g,
                                        blend_drop_max=max_l,share_max=worst))
        assert min(local) <= fit.share_drop <= max(local)
    tab = save(rows, 'rise_corners')
    assert len(tab)==4*len(by_model)==32
    print('Actual visit pairs, blend share')
    print(tab.groupby('lab').share.agg(['min','max']).round(4))
    print('All templates, largest share', tab.loc[tab.share.idxmax()].to_dict())
    checks=save(sensitivity,'rise_stress')
    assert len(checks)==384
    print('Largest share when each of four count rates varies independently')
    print(checks.groupby(['nerr','mag']).share_max.max().unstack())


def contamination():
    # Relax the angular distribution entirely. Hot short-delay W1 (S) can
    # supply at most the earlier measured A. A saturated hot disk (C) can
    # supply at most its projected area cap. Maximize assigned hot W1, as
    # it requires the least associated W2. The long-delay W1 (L) is cooler.
    (a, first, _), (b, last, _) = pub(DA)[1:3]
    A = first[0]
    X, Y = last
    # The same fixed-date covariance as the published-flux test in delays.py.
    # A 0.05 mag floor per measurement plus 0.05 mag shared within each
    # band is added to the published errors, in linearized flux units.
    t, _, _, phot, cov = obs(.05, 'published', .05)
    idx = [1, 2, len(t)+2]
    np.testing.assert_allclose(phot.ravel()[idx], [A,X,Y])
    rng = np.random.default_rng(20150304)
    N = 100000
    aa,xx,yy = rng.multivariate_normal([A,X,Y],cov[np.ix_(idx,idx)],size=N).T
    assert min(aa.min(),xx.min(),yy.min()) > 0
    rows = []
    for D, v, T, d in product([34.8,53.2], [2100.,2300.,2500.],
                               [1500.,1800.,2000.], [120.,150.,180.]):
        _, temp, hot, cold = colors(a,d,D,T)
        assert 0 < cold < hot
        C = unit(DA,T)[0] * (radius(b,v)/R0*D0/D)**2
        Ymin = max(X/hot, (X-(1.-cold/hot)*(A+C))/cold)
        # Independently minimize thermal W2 by linear programming in the
        # relaxed model. Negative headroom flags infeasibility at q=0.
        opt = linprog([1/hot,1/hot,1/cold], A_eq=[[1.,1.,1.]], b_eq=[X],
                      bounds=[(0,A),(0,C),(0,None)],method='highs')
        assert opt.success and abs(opt.fun-Ymin)<1.e-9
        q = 1.-np.maximum(xx/hot,(xx-(1.-cold/hot)*(aa+C))/cold)/yy
        q16,q50,q84 = np.percentile(q,[16,50,84])
        rows.append(dict(a=a,b=b,D=D,v=v,T=T,d=d,A=A,X=X,Y=Y,Tlong=temp,
                         hot=hot,cold=cold,Cmax=C,thermal_W2_min=Ymin,
                         W2_headroom=1.-Ymin/Y, feasible_0=(Ymin<=Y),
                         feasible_20=(Ymin<=.8*Y), N=N, q16=q16,q50=q50,q84=q84))
    tab=save(rows,'W2_headroom')
    print('W2 fraction available for another source in the relaxed grey model')
    print(tab.query('d==150 and v==2300')[['D','T','W2_headroom','q16','q84']])


if __name__ == '__main__':
    pairs()
    contamination()
