"""Test whether the phase transfer between stellar references is stable.

The stellar comparison is blind to B's published or predicted position.
Negative controls undo and reverse metrology. Candidate sky coordinates
are printed separately, after ranking the stellar reference diagnostics.
The alternatives use overlapping light and cannot be combined as epochs.
"""
import astrometric as uv
import os,sys
import numpy as np
from scipy.optimize import minimize_scalar
TAU=2.*np.pi
_get=uv.getdata
def make(mode):
    def corrected(hd,i,met='flux',*args,**kwargs):
        if mode=='pipeline':return _get(hd,i,'pipeline',*args,**kwargs)
        o=_get(hd,i,'flux',*args,**kwargs)
        if mode=='flux':return o
        raw=uv.archive(hd,i)
        delta={'zero':1.,'reverse':2.}[mode]*TAU*raw['flux_met'][:,None]/o['w']
        o['theta']+=delta
        o['z']*=np.exp(1j*delta)
        return o
    return corrected
def phase(z):
    return np.angle(z.sum()),abs(z.sum())/np.abs(z).sum()
def drift(seq,freq,v):
    # Search group delays without assuming the correct cycle at 2.2 um.
    B=np.exp(-1j*TAU*seq[:,None]*(freq-np.mean(freq)))
    profile=abs(B@v)
    i=profile.argmax()
    def val(x):return -abs(v@np.exp(-1j*TAU*x*(freq-np.mean(freq))))
    r=minimize_scalar(val,method='bounded',bounds=(seq[i]-.1,seq[i]+.1))
    return r.x,-r.fun/np.sum(abs(v))
def calibrator(hd,night,mode):
    seq=np.linspace(-40.,40.,801)
    table=uv.associations(hd,night)
    stars=[int(k['ix']) for k in table if k['role']=='on_axis']
    cut=.2*np.mean([np.mean(abs(uv.archive(hd,i)['VISDATA_FT'])) for i in stars])
    data={i:uv.getdata(hd,i,lowft=cut) for i in stars}
    means={i:uv.mean_ref(d) for i,d in data.items()}
    out=[]
    for a,b in zip(stars,stars[1:]):
        for h in range(6):
            L=means[a][h];R=means[b][h]
            w=data[a]['w']*1.e6
            sel=np.isfinite(L+R)&(w>=2.04)&(w<=2.40)&(abs(L)*abs(R)>0.)
            if sel.sum()<15:continue
            z=L[sel]*R[sel].conj();z=z/np.sqrt(abs(z))
            rad,coh=phase(z);delay,coh2=drift(seq,1./w[sel],z)
            out.append(dict(hd=hd,night=night,mode=mode,a=a,b=b,baseline=h,phase=rad,absphase=abs(rad),
                  band_coherence=coh,delay_um=delay,max_coherence=coh2,n=sel.sum()))
    return out
def one(i):
    t,k=divmod(i,4);hd='h206'
    night=['58681','58708','60462','60491','60428','60516'][t]
    mode=['flux','pipeline','zero','reverse'][k]
    uv.getdata=make(mode)
    target=uv.published(hd,night)
    key=night+'_'+mode
    refs=calibrator(hd,night,mode)
    uv.save('refstable_'+key,refs)
    print('stars',key,len(refs),np.median([r['absphase'] for r in refs]),flush=True)
    q=uv.setup(hd,night)
    s=uv.Surface(uv.rows(q),np.mean([a['pos'] for a in q],axis=0),35.,.32)
    axis,grid=s.grid(.38)
    points=s.top(axis,grid['all'],number=12)
    best=uv.location(points[0]);direct=s.exact(best)
    err=abs(direct-points[0]['gain']);assert err<.30,err
    mu=s.get(target[None,:])[0]
    local=s.local(target,margin=1.)
    dd=sum(2*r.n-r.Q.shape[1] for r in s.r)-len(s.labels)-2
    var=max(1.,(s.total-direct)/dd)
    rec=dict(hd=hd,night=night,mode=mode,n=len(s.r),variance=var,east=best[0],north=best[1],
        gap=(direct-points[1]['gain'])/var,gain=direct/var,at_published=mu/var,
        gain_near=local['gain']/var,nearE=local['east'],nearN=local['north'],err=err,
        distance=np.linalg.norm(best-target),
        stars=len(refs),absphase=np.median([a['absphase'] for a in refs]),
        p90phase=np.quantile([a['absphase'] for a in refs],.9),
        incoherent=np.mean([a['absphase']>np.pi/2. for a in refs]),
        median_delay=np.median([abs(a['delay_um']) for a in refs]),
        p90delay=np.quantile([abs(a['delay_um']) for a in refs],.9))
    uv.save('mettest_'+key,[rec]);print(rec,flush=True)
if __name__=='__main__':one(int(os.environ['SLURM_ARRAY_TASK_ID']))

