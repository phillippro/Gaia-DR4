"""Completeness of the Gaia-only search conditional on the G 210-26 scans.

One new Monte Carlo stream per repetition. No period information is supplied
to the detector. The detection threshold is frozen from the 14-source run.
Scale mass using *total* subsystem mass. The apparent angular signal scales
as m * Mtot**(-2/3) at fixed parallax and period for a dark satellite.
"""
import geometry as g
import numpy as np
import sys,time
from scipy.stats import qmc
OUT=g.P/'curve'
NOM=50.
# Values correspond to regular mass fractions at 50 and the 5% and 10%
# mass fraction anchors at both alternative mass scales.
Q=sorted(set([0.,.01,.02,.025,.03,.035,.04,.045,.05,.055,.06,.065,.07,.075,.08,.085,.09,.095,.10,.105,.11,.115,.12,.13,.15]+
             [q*(m/NOM)**(1./3) for m in [25.,75.] for q in [.03,.05,.08,.10]]))
def trial(setting,r,n,check=False):
    key='g210';t0=time.time();a=g.Dual(key,setting)
    U=qmc.Sobol(6,scramble=True,seed=821651+r).random_base2(int(np.log2(n)))
    assert len(U)==n
    p,alpha,S=a.signal(U,100.,300.,1)
    rng=np.random.default_rng(789901+r)
    rows=g.read(g.R/('null_%s_%s.csv'%(key,setting)))
    cut=max(float(row['B99']) for row in rows);dB=a.scan(a.y[None])[0][0,1]
    assert len(rows)==4 and abs(float(rows[0]['dB'])-dB)<1.e-5
    assert abs(NOM-a.MB)<1.e-8 and dB<cut
    # Hold all trial orbits fixed when comparing search choices. Independent
    # signs per group condition on the residuals of the null fit.
    G=a.resample(rng,n,'normal');A=a.host_signal(rng,n)
    W=a.resample(rng,n,'block3')
    scenarios={'normal':G,'planet':G+A,'sign3planet':W+A}
    bins=[(100.,300.,'all',np.ones(n,dtype=bool)),
          (100.,144.,'early',p<144.),(144.,208.,'middle',(p>=144.)&(p<208.)),(208.,300.,'late',p>=208.),
          (100.,300.,'e<0.4',U[:,2]<.5),(100.,300.,'e>=0.4',U[:,2]>=.5)]
    if check:
        # Validate Kepler mass scaling by regenerating the whitened orbits.
        mx=0.
        for m in [25.,75.]:
            a.MB=m
            pp,al,T=a.signal(U,100.,300.,1)
            q=.073
            s2=q*m/NOM*(NOM/m)**(2./3)
            assert abs(s2-q*(m/NOM)**(1./3))<1.e-12
            mx=max(mx,np.max(abs(q*T-s2*S)))
            np.testing.assert_allclose(al*q,alpha*s2,atol=1.e-9,rtol=0.)
        assert mx<1.e-9
        a.MB=NOM
    out=[]
    for lab,Z in scenarios.items():
        counts=np.zeros((len(Q),len(bins),4))
        for i in range(0,n,64):
            sl=slice(i,i+64)
            y=a.waves(Z[sl],1);s=a.waves(S[sl],1)
            # Quadratic expansion avoids constructing full time series
            # at each mass. The peak still covers the entire search.
            const=np.einsum('ijn,ijn->ij',y,y)
            cross=2.*np.einsum('ijn,ijn->ij',s,y)
            poly=np.einsum('ijn,ijn->ij',s,s)
            for j,q in enumerate(Q):
                h=const+q*(cross+q*poly)
                z=h.max(axis=1);per=a.p[h.argmax(axis=1)]
                det=z>cut;ok=abs(per/p[sl]-1.)<.10
                st=np.c_[det,det&ok,z<=dB,det&~ok]
                if check:
                    d,k=a.peak(a.waves(Z[sl]+S[sl]*q,1))
                    assert np.max(abs(d-z))<1.e-7 and np.array_equal(k,per)
                for k,b in enumerate(bins):counts[j,k]+=st[b[3][sl]].sum(axis=0)
        for j,q in enumerate(Q):
            for k,(lo,hi,band,m) in enumerate(bins):
                if not m.any():continue
                d,rec,quiet,alias=counts[j,k]
                assert d==rec+alias
                out.append(dict(key=key,setting=setting,law=lab,rep=r,band=band,lo=lo,hi=hi,n=m.sum(),
                    nfreq=len(a.p),B99=cut,dB=dB,alpha=np.median(alpha[m])*q,q50=q,m50=q*NOM,
                    detect=int(d),recover=int(rec),as_quiet=int(quiet),alias=int(alias)))
    if check:print('validated',setting,n,mx)
    else:
        OUT.mkdir(exist_ok=True)
        g.write(OUT/('%s_%d.csv'%(setting,r)),out)
    print(setting,r,n,len(out),time.time()-t0,flush=True)
if __name__=='__main__':
    i=int(sys.argv[1]);n=int(sys.argv[2]);sets=['common','solo','angle']
    if i<0:
        for s in sets:trial(s,60,n,True)
    else:trial(sets[i%3],i//3,n)

