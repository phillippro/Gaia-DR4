"""Normalize model priors, propagate host and calibration uncertainty, produce summaries."""
from model import *
from scipy.stats import qmc
from scipy.special import gammainccinv
import pandas as pd
import sys
def q(x,w,frac=(.16,.5,.84)):
    ix=np.argsort(x)
    return np.interp(frac,(w[ix].cumsum()-.5*w[ix])/w.sum(),x[ix])
def stats(row,name,x,w):
    for k,v in zip([16,50,84],q(x,w)):row[f'{name}{k}']=v
def normw(lw):return np.exp(lw-logsumexp(lw))
def ratio(m,star,mode):
    return logdensity(m,*(XP[star] if mode=='xp' else ((.95,.2) if mode=='low' else MS[star])))-logdensity(m,*M0[star])
def priors(mod,power=18):
    V={}
    for u in np.array_split(qmc.Sobol(mod.ndim,seed=892).random_base2(power),2**(power-13)):
        m,i,o=mod.calc(u)
        ok=np.ones(len(m),bool)
        if i is not None and o is not None:ok&=hierarchy(i,o,m)>1
        if mod.light=='ms':
            for el in [i,o]:
                if el is not None:ok&=(el[1]<m)
        sel={'base':ok,'xp':ok,'low':ok}
        if o is not None:sel['60yr']=ok&(o[0]<60)
        if i is not None:sel['min30']=ok&(i[1]>.03)
        for name,b in sel.items():
            V[name]=V.get(name,0)+np.sum(b*np.exp(ratio(m,mod.star,name)))/2**power
    return V
def resample(u,w,n,rng):
    return u[np.searchsorted(np.cumsum(w)/w.sum(),(rng.random()+np.arange(n))/n)]
def params(m,u,rng):
    h,i,o=m.calc(u)
    al,v=m.motion(u)
    la,plx,chi,sig=m.astro(al)
    a=.5*m.nu
    lo=gammaincc(a,chi/200);hi=gammaincc(a,chi/.72)
    scale=np.sqrt(chi/(2*gammainccinv(a,lo+(hi-lo)*rng.random(len(h)))))
    plx=plx+sig*scale*rng.normal(size=len(u))
    lr=m.spec(v);marg=logsumexp(lr,axis=1)
    j=(np.exp(lr-marg[:,None]).cumsum(axis=1)<rng.random((len(h),1))).sum(axis=1).clip(max=len(m.jit)-1)
    val=dict(m1=h,pi=plx,astscale=scale,jit=m.jit[j])
    D=np.column_stack([np.ones(len(m.ins))]+[m.ins==name for name in m.offset_pr])
    prec=np.diag([0]+[1/s**2 for s in m.offset_pr.values()])
    errors=m.err**2+np.array([dict(GaiaRVS=.3,APOGEE=.15,RAVE=1.)[z] for z in m.ins])**2
    wt=1/(errors+m.jit[j,None]**2)
    C=np.linalg.inv((D.T[None]*wt[:,None,:])@D+prec)
    coef=(C@(((m.v-v)*wt)@D)[:,:,None]+np.linalg.cholesky(C)@rng.normal(size=(len(h),D.shape[1],1)))[:,:,0]
    for k,ins in enumerate(['gamma']+list(m.offset_pr)):val[ins]=coef[:,k]
    for prefix,el in [('in',i),('out',o)]:
        if el is None:continue
        P,m2,e=el[:3];A,B,N=basis(el);inc=np.arccos(N[:,2].clip(-1,1))
        light=beta(m2,m.star) if m.light=='ms' else 0.*m2
        if prefix=='in' and m.do and m.light=='ms':light/=1-beta(o[1],m.star)
        ar,b=geometry(el,h+(i[1] if prefix=='out' and m.di else 0.))
        for name,x in dict(P=P,m=m2,e=e,inc=np.degrees(inc),ar=ar,beta=light,
            a0=ar*abs(b-light)*plx,K=TWOPI*G_AU*ar*b/P*np.sin(inc)/np.sqrt(1-e*e)).items():
            val[prefix+'_'+name]=x
    if m.kind=='H':val['hier']=hierarchy(i,o,h)
    return val,la,marg,al,v
def report(star,kind,light,patterns=None,ns=12000):
    model=Model(star,kind,light)
    pre=f'{star}{kind}_{light}'
    files=sorted(Path('runs').glob(pre+'_[12]??.npz')) if not patterns else patterns
    pri=priors(model)
    draws=[];checks=[];rng=np.random.default_rng(2324)
    for f in files:
        d=np.load(f)
        assert len(d['u']) and abs(logsumexp(d['lw']))<1.e-5
        h=model.calc(d['u'])[0]
        z=d['z']+logsumexp(d['lw']+ratio(h,star,'base'))-np.log(pri['base'])
        w=normw(d['lw']+ratio(h,star,'base'))
        checks.append(dict(job=pre,file=f.name,prior=pri['base'],logZ=z,neff=float(d['ess']),samples=int(d['ncall']),n_live=int(d['nlive']),post_ess=1./(w@w)))
        for j,el in zip(['in','out'],model.calc(d['u'])[1:]):
            if el is not None:
                checks[-1][j+'_P50']=q(el[0],w)[1];checks[-1][j+'_m50']=q(el[1],w)[1]
        draws.append(resample(d['u'],normw(d['lw']),ns,rng))
    u=np.vstack(draws)
    mix=np.repeat(normw(np.array([float(np.load(f)['z']) for f in files])),ns)*len(files)
    zraw=logsumexp([float(np.load(f)['z']) for f in files])-np.log(len(files))
    batch=[params(model,u0,rng) for u0 in np.array_split(u,int(np.ceil(len(u)/1024)))]
    vals={k:np.concatenate([b[0][k] for b in batch]) for k in batch[0][0]}
    la,lr,al,v=[np.concatenate([b[k] for b in batch]) for k in (1,2,3,4)]
    ans=[]
    def summarize(name,delta=0.,selector=True,pr='base'):
        prop=np.log(mix)+ratio(vals['m1'],star,pr)+delta
        prop=np.where(selector,prop,-np.inf)
        z=zraw+logsumexp(prop)-np.log(len(u))-np.log(pri[pr])
        w=normw(prop)
        row=dict(job=pre,idx=star,model=kind,light=light,test=name,logZ=z,ess_frac=1./(w@w*len(w)),peak=w.max())
        for k,x in vals.items():
            if k in ('gamma','APOGEE','RAVE','jit','astscale','pi') and name!='base':continue
            stats(row,k,x,w)
        if model.do:
            for cut in (.08,1.,1.4,3.):row['p_outer_lt_'+str(cut)]=w@(vals['out_m']<cut)
        if model.di:
            row['p_inner_substellar']=w@(vals['in_m']<.08)
            row['p_inner_lt_20mj']=w@(vals['in_m']<20./1047.35)
            row['p_inner_nss_scale']=w@((vals['in_a0']>.1345)&(vals['in_a0']<.2144))
        ans.append(row)
        if name=='base':
            # Compact posterior for plotting. The high precision quantiles above use all draws.
            ix=resample(np.arange(len(u)),w,2048,rng)
            np.savez_compressed('runs/'+pre+'.posterior.npz',u=u[ix],**{k:x[ix] for k,x in vals.items()})
    summarize('base');summarize('xp',pr='xp')
    if star==17:summarize('low',pr='low')
    return ans,checks
if __name__=='__main__':
    Path('results').mkdir(exist_ok=True)
    args=sys.argv[1:] or sorted(set(x.stem.rsplit('_',1)[0] for x in Path('runs').glob('1[27][HLS]_*_[12]??.npz')))
    for pre in args:
        sk,l=pre.split('_')
        rows1,rows2=report(int(sk[:2]),sk[2:],l)
        print(pre,len(rows2),[(x['test'],round(x['logZ'],2),round(x.get('out_m50',x.get('in_m50')),3),round(x['ess_frac'],3)) for x in rows1 if x['test'] in ('base','xp','free')],flush=True)
        for tp,z in [('posterior',rows1),('replicas',rows2)]:
            pd.DataFrame(z).to_csv('results/'+pre+'_'+tp+'.csv',index=False,float_format='%.9g')
