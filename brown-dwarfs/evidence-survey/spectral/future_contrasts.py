"""Posterior-predict the reserved 2027 contrasts before any new measurements.

One velocity zero point for all six planned nights. Relative astrometry
uses a common angular frame. All output is later minus earlier. No new
spectrum or position enters any model or any weight here.
"""
from plan_choose import *
from scipy.special import ndtr
from scipy.optimize import brentq
import itertools,sys
DATES6=['2027-'+s for s in ('01-05','01-20','03-05','09-05','10-20','12-20')]
DATES2=[('2027-09-05','2027-10-20',.03),('2027-09-05','2027-11-05',.1),
        ('2027-01-20','2027-03-05',.03)]
def bank(tag,h):
    pieces=[];log=[]
    for r in TRAIN:
        with np.load(filename(tag,r,True)) as f:
            m,V=datum(f,h)
            x={name:f[name+'_'+h].astype(float) for name in ('orbit','A','B','sky','rv')}
            assert x['sky'].shape==(32768,N,2) and np.max(abs(x['rv'][:,0]))<1e-8
            x['cov']=V;pieces.append(x);log.append(float(f['z_'+h]))
            np.testing.assert_allclose(f['t'],column(DAYS,'bjd'),atol=1e-7,rtol=0)
    q={n:np.concatenate([a[n] for a in pieces]) for n in pieces[0]}
    q['w']=np.repeat(np.exp(log-logsumexp(log))/32768.,32768)
    assert abs(q['w'].sum()-1)<1e-8
    return q
def marginal(w,mu,s):
    mu=np.asarray(mu)
    if s is None:
        i=np.argsort(mu)
        return np.interp([.05,.16,.50,.84,.95],np.cumsum(w[i])-.5*w[i],mu[i])
    def cdf(v):return w@ndtr((v-mu)/s)
    a,b=min(mu)-9*np.max(s),max(mu)+9*np.max(s)
    q=np.array([brentq(lambda x:cdf(x)-p,a,b,xtol=1e-8) for p in [.05,.16,.5,.84,.95]])
    assert np.all(np.diff(q)>0) and abs(cdf(q[2])-.5)<1e-5
    return q
def run(index):
    tag=TAGS[index];rows=[]
    for h in ['none','B','peak','alias']:
        q=bank(tag,h);w=q['w']
        def result(kind,a,b,formal,obs,s,phys,component,unit):
            assert a<b and np.isfinite(phys+obs+component).all()
            row=dict(tag=tag,model=h,obs=kind,unit=unit,first=a,second=b,formal=formal,n=len(w),
                     ESS=1./(w@w),p_positive=w@ndtr(obs/s),mean=w@obs,
                     rms=np.sqrt(w@((obs-w@obs)**2+s**2)))
            for k,y,u in [('observation',obs,s),('conditional',obs,None),('physical',phys,None),('inner',component,None)]:
                for suff,v in zip(['05','16','50','84','95'],marginal(w,y,u)):row[k+suff]=v
            rows.append(row)
        for a,b in itertools.combinations(DATES6,2):
            i,j=DATES.index(a),DATES.index(b);delta=lambda k:q[k][:,j]-q[k][:,i]
            e=q['cov'];raw=e[:,i,i]+e[:,j,j]-2*e[:,i,j]
            assert min(raw)>-1.e-4
            # The time-dependent velocity from the very wide orbit is
            # part of the physical velocity. Do not assign it to the satellite.
            result('RV',a,b,50.,delta('rv'),np.sqrt(raw+2*50.**2),delta('orbit'),delta('orbit'),'m/s')
            for k in list(rows[-1]):
                if k.startswith('inner'):rows[-1][k]=''
        for a,b,sd in DATES2:
            i,j=DATES.index(a),DATES.index(b)
            for l,kind in enumerate(['east','north']):
                y=q['sky'][:,j,l]-q['sky'][:,i,l];p=q['B'][:,j,l]-q['B'][:,i,l]
                if h=='none':assert abs(p).max()==0.
                result(kind,a,b,sd,y,np.sqrt(2)*sd,y,p,'mas')
    save('reserved_'+tag+'.csv',rows);print(tag,len(rows),flush=True)
if __name__=='__main__':run(int(sys.argv[1]))
