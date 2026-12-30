"""Local refits to disjoint AL time blocks. All non-AL observations are conditioning data."""
import os, sys, json, time, argparse
from pathlib import Path
for key in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','VECLIB_MAXIMUM_THREADS','MKL_NUM_THREADS']:
    os.environ[key]='1'
import numpy as np
from scipy.optimize import least_squares
from multiprocessing import get_context
ROOT=Path(__file__).resolve().parents[1]
SIX=ROOT/'work/six'
sys.path.insert(0,str(SIX))
wd=Path.cwd()
os.chdir(SIX)
import model as m
os.chdir(wd)
SEEDS=json.loads((ROOT.parent/'nbody/alias/seeds.json').read_text())
OUT=ROOT/'results'
CACHE=OUT/'fits'
CACHE.mkdir(exist_ok=True)
sig=np.hypot(m.se,.07)
folds=np.digitize(m.t,np.linspace(m.t.min(),m.t.max(),6)[1:-1])
assert np.min(np.diff(m.t)[np.diff(folds)>0])>1
extra=np.column_stack([f(i*m.ang) for i in (4,6) for f in (np.sin,np.cos)])
def design(mode):
    H=m.X.copy()
    if mode=='base':return H,np.zeros((0,9)),np.empty(0)
    H=np.c_[H,extra]
    if mode=='free':return H,np.zeros((0,13)),np.empty(0)
    prior=json.loads((OUT/'prior.json').read_text())[mode]
    sd=np.asarray(prior['sd_mas'])
    return H,np.c_[np.zeros((4,9)),np.diag(1/sd)],np.asarray(prior['center_mas'])/sd

def evaluate(model,x,train,design_parts,step=2,y=None,detail=False):
    """Match six/model.py fit=True, profiling linear terms only on training rows."""
    H,P,p=design_parts
    if y is None:y=m.y
    N=model.N
    s=model.sim(x,h=model.h/step)
    nres=train.sum()+len(p)+len(m.rv)+len(m.ra)+8+48+2
    if s is None:return np.full(nres,1e5)
    mass=model.masses(x)
    mags=np.array([np.interp(mass,m.grid[:,0],c) for c in m.grid[:,2:].T])
    mags[:,1:3]+=x[N:N+2]
    flux=10**(-.4*mags)*np.minimum(1,mass/.079)**6
    total=flux.sum(1)
    fg,fh=(flux/total[:,None])[[1,4]]
    sky=s[:m.n,:,0]@fg*m.ca+s[:m.n,:,1]@fg*m.sa
    H=H.copy()
    H[:,2]+=sky
    D=np.vstack([H[train]/sig[train,None],P])
    b=np.linalg.lstsq(D,np.r_[y[train]/sig[train],p],rcond=None)[0]
    if b[2]<=0:return np.full(nres,1e5)
    diff=y-H@b
    res=[diff[train]/sig[train],P@b-p]
    for a,err,v,j in [(m.rv,m.er,s[m.n:-4,0,2],.55),(m.ra,m.ea,s[-4:,0,2],.17)]:
        u=np.hypot(err,j)
        z=a-v
        res.append((z-np.average(z,weights=u**-2))/u)
    res.append(m.L@(-2.5*np.log10(total)+5*np.log10(100/b[2])+.04*m.A-m.obs))
    dv=np.clip(s[-4:,1:,2]-s[-4:,0:1,2],-179.99,179.99)+180
    i=dv.astype(int)
    f=(dv-i)[:,:,None]
    tpl=m.D['tpl']
    pred=(tpl[i]*(1-f)+tpl[i+1]*f).transpose(0,2,1)@fh[1:]
    res.extend([((pred-pred.mean(0)-m.D['spec'])/.035).ravel(),x[N:N+2]/.4])
    r=np.concatenate(res)
    if detail:return r,diff,b,fg
    return r

def solve(job):
    mode,k,fold,j,cap=job
    file=CACHE/f'{mode}_{k}_{fold}_{j}.npz'
    if file.exists() and not (cap>0 and needs_more(file,cap)):return file.name+' cached'
    start=time.time()
    model=m.Model(k)
    train=folds!=fold
    x=model.start(0) if j<0 else np.array(SEEDS[f'{k}_{j}'])
    idx=np.delete(np.arange(len(x)),np.arange(model.N+2,model.N+5))
    parts=design(mode)
    if file.exists():
        with np.load(file) as z:
            x=z['x'].copy()
            done=int(z['nfev'])
    else:done=0
    def fun(q):
        x[idx]=q
        return evaluate(model,x,train,parts)
    opt=least_squares(fun,x[idx],bounds=(model.lo[idx],model.hi[idx]),max_nfev=cap-done,
                      ftol=1e-7,x_scale='jac')
    x[idx]=opt.x
    r,diff,b,fg=evaluate(model,x,train,parts,detail=True)
    r4,diff4,b4,fg4=evaluate(model,x,train,parts,step=4,detail=True)
    assert np.allclose(opt.fun,r,atol=1e-7)
    elapsed=time.time()-start
    tmp=file.with_suffix('.part.npz')
    np.savez(tmp,x=x,b=b,diff=diff,fg=fg,train=train,chi=r@r,test=np.sum((diff[~train]/sig[~train])**2),
             nfev=done+opt.nfev,status=opt.status,optimality=opt.optimality,chi4=r4@r4,diff4=diff4,elapsed=elapsed)
    tmp.replace(file)
    return f'{file.name} {opt.status} {opt.nfev+done} {r@r:.3f} {elapsed:.2f} s'

def needs_more(file,cap):
    with np.load(file) as data:return data['status']==0 and data['nfev']<cap

def match():
    a=[]
    for k in (3,22):
        model=m.Model(k)
        for j in range(3):
            x=np.array(SEEDS[f'{k}_{j}'])
            old=model.evaluate(x,h=model.h/2,fit=True)
            new=evaluate(model,x,folds!=-1,design('base'))
            err=max(abs(new-old))
            assert err<1e-7
            train=folds!=2
            changed=m.y.copy()
            changed[~train]+=123
            for mode in ('base','free','field'):
                args=(model,x,train,design(mode))
                assert np.array_equal(evaluate(*args),evaluate(*args,y=changed))
            a.append([k,j,err])
    np.savetxt(OUT/'replay.csv',a,header='model,chain,max_difference',comments='',delimiter=',',fmt=['%d','%d','%.12g'])
    print('all 6 residual vectors match and 18 masking tests passed',max(z[2] for z in a))

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--modes',nargs='+',default=['base','free','field'])
    p.add_argument('--starts',nargs='+',type=int,default=[-1,0,1,2])
    p.add_argument('--folds',nargs='+',type=int,default=[0,1,2,3,4,-1])
    p.add_argument('--models',nargs='+',type=int,default=[3,22])
    p.add_argument('--workers',type=int,default=5)
    p.add_argument('--cap',type=int,default=160)
    p.add_argument('--check',action='store_true')
    a=p.parse_args()
    if a.check:match()
    else:
        jobs=[(mode,k,fold,j,a.cap) for j in a.starts for fold in a.folds for mode in a.modes for k in a.models]
        with get_context('spawn').Pool(a.workers) as pool:
            for msg in pool.imap_unordered(solve,jobs):print(msg,flush=True)
