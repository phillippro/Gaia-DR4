"""Test a moving, unresolved pair against variable line broadening.

All velocities and broadening scales in km/s, line fraction is not a mass.
Scores are descriptive reductions of penalized pixel chi-square. No iid
likelihood or formal detection thresholds for correlated spectral residuals.
"""
from kprofile import *
from itertools import product
def design(mode,n):
    if mode in ('steady','spin','one','gauss'):
        J=[[0,1]] if n==1 else [[0,1],[0 if mode=='steady'else 2,1 if mode in ('steady','spin')else 3]]
    else:
        J=[[0,1,2,3,4]] if n==1 else [[0,1,2,3,4],[5,1,6,3,4]]
        # Both total velocity displacement and relative motion may be free.
        if mode=='twin':
            for j in J:j[3]=1
        if mode=='fixed2':J[-1][2]=2
        if mode=='fixed1':J[-1][0]=0
        if mode=='lighting':J[-1][4]=7
        if mode=='frozen':
            J[-1][0]=0;J[-1][2]=2;J[-1][4]=7
    ix,J=np.unique(J,return_inverse=True)
    J=J.reshape(n,-1)
    L=np.array([-35.,1.8,-35.,1.8,.015,-35.,-35.,.015])[ix]
    H=np.array([35.,38.,35.,38.,.985,35.,35.,.985])[ix]
    if J.shape[1]==2:
        L=np.array([-35.,1.8,-35.,1.8])[ix];H=np.array([35.,38.,35.,38.])[ix]
    scale=np.ones(len(ix));scale[ix>=0]=1.
    if J.shape[1]==5:scale[np.isin(ix,[4,7])]=1./24.
    return J,L/scale,H/scale,scale
def solve(epoch,mode,rough=False,prior=None):
    J,lo,hi,scale=design(mode,len(epoch));normal=mode=='gauss'
    def evaluate(p):
        q=(scale*p)[J];cost=0.;g=np.zeros_like(p)
        for a,u,j in zip(epoch,q,J):
            y,grad=a.cost(u,normal)
            cost+=y
            np.add.at(g,j,grad)
        return cost,g*scale
    # Optimize velocities separately from line contrast. Provide physically
    # distinct starting configurations for the line ordering on each night.
    def starts():
        p=np.zeros(len(lo))
        if J.shape[1]==2:
            for r in ([8.,19.] if not rough else [12.]):
                for i,j in enumerate(J):p[j]=[-i*3.,r]
                yield p/scale
            return
        if prior is not None:
            for m in prior:
                for j,m1 in zip(J,m):p[j]=m1
                yield p/scale
        vals=[(0.,21.,.3,8.,9.),(0.,-21.,.3,8.,9.),(12.,23.,.48,5.,9.),(12.,-23.,.48,5.,9.)]
        if not rough:
            vals.extend([(0.,17.,.5,5.,15.),(-15.,26.,.2,11.,15.),(-14.,-23.,.25,10.,6.),
                (9.,-32.,.15,12.,7.),(0.,4.,.35,6.,28.),(0.,-5.,.45,22.,7.),
                (4.,22.,.7,4.,11.),(4.,-22.,.7,4.,11.),(-12.,-30.,.64,16.,6.)])
        for sep,sep2,f,rot,rot2 in vals:
            for i,j in enumerate(J):
                a=sep if i==0 and len(J)>1 else sep2
                p[j]=[-i*4.-a*f,rot,-i*4.+a*(1.-f),rot2,f]
            yield p/scale
    rows=[]
    for x in starts():
        fit=minimize(evaluate,np.clip(x,lo,hi),jac=True,bounds=list(zip(lo,hi)),method='L-BFGS-B',
                options=dict(maxiter=250,ftol=1.e-12,gtol=1.e-6,maxls=24))
        if np.isfinite(fit.fun):rows.append(fit)
    best=min(rows,key=lambda a:a.fun)
    pars=(best.x*scale)[J].copy()
    # Name the deeper set of lines first at the first epoch for equal
    # templates. Distinct templates keep their labels on both nights.
    if J.shape[1]==5 and not epoch[0].two and pars[0,4]>.5:
        pars[:,:4]=pars[:,[2,3,0,1]]
        pars[:,4]=1.-pars[:,4]
    s=sorted([r.fun-best.fun for r in rows])
    extra=dict(trials=len(rows),near=sum(d<.01 for d in s),worst=s[-1],ok=int(best.success),
        npar=len(lo),bound=np.count_nonzero(np.minimum(hi-best.x,best.x-lo)<.02),gnorm=np.linalg.norm(best.jac))
    return pars,extra
def measure(epoch,obj,fit,mode,hold=None):
    pars,extra=fit
    result=extra.copy()
    normal=mode=='gauss'
    result.update(chi=0.,pix=0,nprof=0,gain=0.)
    if hold:
        result['held']=result['held_free']=result['held_n']=0.
    for n,(key,a,m)in enumerate(zip(EP[obj],epoch,pars)):
        ss,u=a.predict(m,norm=normal);assert ss>=-.0001
        result['chi']+=ss;result['gain']+=a.S-ss;result['pix']+=a.npix;result['nprof']+=a.n
        for k,v in zip(('v','w','u','z','f'),m):
            result[k+key]=v+(VELBASE[obj] if k in ('v','u')else 0.)
        result['line'+key]=np.mean(u)
        result['rms'+key]=np.sqrt(ss/a.npix)
        if hold:
            h=hold[n]
            c=h.predict(m,norm=normal)[0]
            result['held_free']+=c
            # Train/validation by order uses new line contrasts in all cases.
            matched=np.array_equal(h.groups,a.groups)
            result['held']+=h.predict(m,u,normal)[0] if matched else c
            result['held_n']+=h.npix
            result['held'+key]=c
        if len(m)>2:
            result['sep'+key]=m[2]-m[0]
            result['cent'+key]=(1.-m[4])*m[0]+m[4]*m[2]+VELBASE[obj]
    if len(epoch)>1:
        result['dv']=result['vM']-result['vN']
        if pars.shape[1]>2:
            result['du']=result['uM']-result['uN']
            result['dcent']=result['centM']-result['centN']
            slope=result['dv']-result['du']
            result['Fmass0']=result['dv']/slope if abs(slope)>1.e-7 else np.nan
    return result
def modes(k,f):
    if k=='w04B':return ('one','gauss','twin','double') if f not in ('mix','invert')else ('double',)
    first=('steady','spin','one','gauss') if f not in ('mix','invert') else ()
    return first+('twin','double','fixed1','fixed2','lighting','frozen')
def run(k,r,flav,sets,fast=False):
    d=load(k,r);rows=[]
    for cut in sets:
        by='each' if cut=='each'else 'j'
        epoch=group(d,k,cut if by=='j'else 'all',flav,by)
        peers={'strong':'weak','weak':'strong','first':'second','second':'first','nodA':'nodB','nodB':'nodA'}
        if cut.startswith('remove'):peers[cut]='only'+cut[-1]
        hold=group(d,k,peers[cut],flav) if cut in peers else None
        fits={};rec=[]
        for m in modes(k,flav):
            prior=[fits[g][0]for g in ('twin','double')if g in fits]
            fit=solve(epoch,m,fast and cut!='all',prior=prior)
            fits[m]=fit
            v=measure(epoch,k,fit,m,hold)
            v.update(target=k,rule=r,templates=flav,cut=cut,mode=m)
            rec.append(v)
            print(k,r,flav,cut,m,round(v['chi'],2),np.round(fit[0].reshape(-1),2),flush=True)
        base=next((g for g in rec if g['mode']=='one'),None)
        if base is not None:
            for a in rec:
                for name0 in ('chi','held','held_free','heldN','heldM','heldS'):
                    if name0 in base:a['gain_'+name0]=base[name0]-a[name0]
        rows.extend(rec)
    return rows
def main():
    idx=int(os.getenv('SLURM_ARRAY_TASK_ID',0))
    keys,rules,flavs,masks=(s.split(',')for s in sys.argv[1:5])
    k,r,f,z=list(product(keys,rules,flavs,masks))[idx]
    t=time.time()
    rows=run(k,r,f,z.split('+'),'fast'in sys.argv)
    PRO.mkdir(exist_ok=True)
    save(PRO/f'fit_{k}_{r}_{f}_{z}.csv',rows,names=list(dict.fromkeys(y for a in rows for y in a.keys())))
    print(len(rows),time.time()-t,flush=True)
if __name__=='__main__':main()
