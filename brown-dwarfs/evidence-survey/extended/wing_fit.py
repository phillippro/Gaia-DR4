"""Sensitivity to a background gradient in full 1D AF2-9 windows.

Approximate symmetric profiles in the native samples. Within-CCD
differences avoid attributing the entire profile mismatch to a planet.
No per-window fit replaces the official Gaia centroid in the base model.
"""
from pathlib import Path
import numpy as np,csv,os,sys,math
from collections import defaultdict
from scipy.optimize import least_squares
F=Path(__file__).resolve().parent/'windows'
def put(p,g):
    if not g:return
    with open(p,'w',newline='') as h:
        w=csv.DictWriter(h,fieldnames=list(dict.fromkeys(x for v in g for x in v)))
        w.writeheader();w.writerows(g)
def read(p):
    with open(p) as h:return list(csv.DictReader(h))
def profile(x,y,slope,beta):
    # Symmetric Gaussian or Moffat core plus an arbitrary level and,
    # for the second fit, an arbitrary local slope. Both use identical
    # weights, bounds and samples. Ignore the constant offset between
    # the image and centroid coordinate systems.
    z=np.maximum(y,1.)+25.;w=z**-.5
    scale=max(100.,float(np.max(y)-np.median(y)))
    def model(p,deriv=False):
        b,h,c,v=p[:4]
        t=(x-c)/v
        if beta:
            f=1.+.5*t*t/beta
            g=f**(-beta)
        else:
            f=1.;g=np.exp(-.5*t*t)
        a=b+h*g+(p[4]*x if slope else 0.)
        if not deriv:return (a-y)*w
        g1=h*g*t/(f*v)
        J=np.column_stack([np.ones_like(x),g,g1,g1*t]+([x] if slope else []))
        return J*w[:,None]
    m=np.median(y[np.abs(x)>2.])
    guess=[m,scale,0.,.83]+([0.] if slope else [])
    lo=[-np.inf,0.,-1.55,.35]+([-np.inf] if slope else [])
    hi=[np.inf,np.inf,1.55,1.6]+([np.inf] if slope else [])
    res=least_squares(model,guess,jac=lambda p:model(p,True),bounds=(lo,hi),
          x_scale='jac',max_nfev=75,ftol=1.e-10,xtol=1.e-10)
    b,h,c,v=res.x[:4]
    valid=res.success and abs(c)<1.5 and .36<v<1.59 and h>0.
    return dict(zero=b,height=h,offset=c,width=v,slope=res.x[4] if slope else 0.,score=2.*res.cost,valid=int(valid))
def evaluate(r):
    z={k:x for k,x in r.items() if not (k.startswith('s') and k[1:].isdigit())}
    n=int(r.get('length',12))
    y=np.array([float(r['s'+str(i)]) for i in range(n)])
    x=np.arange(n)-float(r['center'])
    for beta,name in [(0.,'g'),(2.5,'m')]:
        fit=[profile(x,y,t,beta) for t in (False,True)]
        for t,v in enumerate(fit):
            for k,w in v.items():z[name+str(t)+'_'+k]=w
        z[name+'_shift']=(fit[1]['offset']-fit[0]['offset'])*float(r['unit'])
        z[name+'_gain']=fit[0]['score']-fit[1]['score']
        z[name+'_valid']=int(all(f['valid'] for f in fit) and z[name+'_gain']>=-1.e-3)
    return z
def sample(k):
    f=F/(k+'_B_samples.csv')
    if not f.is_file():return
    data=read(f)
    if not data:return
    rows=[evaluate(r) for r in data if r['ccd_ok']=='1']
    put(F/(k+'_B_fit.csv'),rows)
    print(k,len(data),len(rows),flush=True)
def summarize(k):
    p=F/(k+'_B_fit.csv')
    if not p.exists():return
    rows=read(p);group=defaultdict(list)
    for r in rows:group[r['transit']].append(r)
    scans=read(F/(k+'_B_scans.csv'))
    result=[]
    for u in scans:
        t=u['transit'];a=group[t]
        z=dict(**u,n_used=len(a),complete=int(len(a)>=3))
        if a:
            for f in ['asymmetry','gradient','background','center','angle','projected']:
                y=np.array([float(v[f]) for v in a])
                z['med_'+f]=np.median(y)
            z['abs_asym']=abs(z['med_asymmetry'])
            z['towards']=int(z['med_projected']*z['med_asymmetry']<0.)
            for name in ['g','m']:
                v=[q for q in a if q[name+'_valid']=='1']
                z['valid_'+name]=len(v)
                if not v:continue
                w=np.array([float(q['err'])**-2 for q in v])
                for f in ['shift','gain']:
                    x=np.array([float(q[name+'_'+f]) for q in v])
                    z[name+'_'+f]=np.average(x,weights=w)
                    z[name+'_median_'+f]=np.median(x)
                    z[name+'_sum_'+f]=x.sum()
                z[name+'_applied']=z[name+'_shift']*w.sum()*float(u['formal'])**2
                z[name+'_slope']=np.median([float(q[name+'1_slope']) for q in v])
                z[name+'_min_gain']=min(float(q[name+'_gain']) for q in v)
        result.append(z)
    top=sorted([s for s in result if s['complete']],key=lambda r:-r['abs_asym'])
    for j,t in enumerate(top,1):t['rank']=j
    put(F/(k+'_B_effect.csv'),result)
    if top:print(k,len(top),top[0]['transit'],round(top[0]['med_asymmetry'],3),top[0].get('g_shift'))
    return result
if __name__=='__main__':
    keys=sys.argv[1:]
    if not keys:keys=[v.name.split('_')[0] for v in F.glob('*_B_samples.csv')]
    if 'SLURM_ARRAY_TASK_ID' in os.environ:keys=[keys[int(os.environ['SLURM_ARRAY_TASK_ID'])]]
    for k in keys:sample(k);summarize(k)
