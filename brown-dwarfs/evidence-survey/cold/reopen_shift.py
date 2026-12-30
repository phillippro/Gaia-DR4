"""Paired timing controls using identical projected depths and exposures.

Move each pair of events by a shared offset across a sector, keeping
their orbital separation. Preserve the detector cross-terms, the mask
and the measured noise scales of both visits. All scores condition on
the selected period. No second search is counted in their ranks.
"""
from reopen_test import *
def specs():
    return list(product(SECT,['joint','stellar','outer','quiet','point','stiff'],['line','curve']))
def shifts(a,d,c,b,p):
    # Detectability and conditioning use the actual profiles and errors
    # at the shifted dates. Keep both transits within this sector.
    off=np.arange(-600,601)/48.
    bad=a.t[~a.q]
    results=[];seen=[]
    for u in off:
        if u and (abs(u)<.90 or min(min(abs(bad-(t+u)))for t in c)<b):continue
        if c[0]+u<a.t[0] or c[1]+u>a.t[-1]:continue
        v=[fit(a,d,t+u,b,p,bool(u),True,min_information=1.e-5) for t in c]
        if any(q is None or not all(q.valid)for q in v):continue
        results.append(v);seen.append(u)
    assert len(results)>25 and 0. in seen,(len(results),c)
    return np.array(seen),results
def extract_shift(tag,job):
    s,mode,base=specs()[job]
    a=get(s);mat=design(a,mode)
    b,p=(.52,1)if base=='line'else (.64,2)
    obs=[r for r in rd(R/f'mask_{s}.csv')if r['name']=='box']
    c=[float(r['centre'])for r in obs];n=[int(r['cycle'])for r in obs]
    assert abs(c[1]-c[0]-P14)<1.e-7
    off,res=shifts(a,mat,c,b,p)
    # Save amplitudes after refitting the local baseline at each shifted
    # time. All interpolation for the discovery-only drift test occurs
    # later on these already refitted amplitudes.
    ind=[0,1,2,3,4,5,7,9]
    raw=np.array([[v.loss[:,ind]for v in row]for row in res])
    noise=np.array([[v.sig for v in row]for row in res])
    h=np.array([[[v.noise,v.sky,v.coverage,v.pre,v.post]for v in row]for row in res])
    lab=dict(s=s,mode=mode,base=base,cycles=n,labels=np.array(SITES)[ind],shape=SHAPES)
    # For forecast sensitivity the train/validation split is fixed,
    # and each allowed shift is evaluated by a direct local refit.
    fine=np.arange(-16,17)/192.
    anchor=[];sig=[];cover=[]
    for v in fine:
        a0=[fit(a,mat,t+v,b,p,False,True,min_information=1.e-5) for t in c]
        if any(w is None or not all(w.valid)for w in a0):
            anchor.append(np.full_like(raw[0],np.nan));sig.append(np.full_like(noise[0],np.nan));cover.append([0.,0.])
        else:
            anchor.append([w.loss[:,ind]for w in a0])
            sig.append([w.sig for w in a0]);cover.append([w.coverage for w in a0])
    assert np.max(abs(np.array(anchor)[16]-raw[off==0][0]))<1.e-7
    root=R/tag;root.mkdir(exist_ok=True)
    np.savez_compressed(root/f'pair_{job:02d}.npz',**lab,offset=off,raw=raw,sigma=noise,meta=h,step=fine,
          anchor=anchor,sd=sig,coverage=cover)
    print(job,s,mode,base,len(off),np.sum(np.isfinite(anchor)),np.nanmin(sig),flush=True)
if __name__=='__main__':extract_shift(sys.argv[1],int(os.getenv('SLURM_ARRAY_TASK_ID',0)))
