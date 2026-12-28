"""Star-specific four-state occurrence likelihood with modular mass classification."""
import os
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
from pathlib import Path
from scipy.stats import qmc,beta
from scipy.special import logsumexp,expit,logit
import pandas as pd,numpy as np
rp=Path('results')
names=['none','A','B','AB']
def read(name):return pd.read_csv(rp/name,dtype={'name':str})
def setup():
    global hosts,sims,pr,num
    hosts=read('windows.csv').set_index('name')
    hosts['bright']=pd.read_csv('data/early_bright.csv',dtype={'name':str}).set_index('name').early_bright_phot
    pr=read('host_probabilities.csv')
    sims=pd.read_parquet(rp/'trials.parquet')
    num=len(sims)//(6*len(hosts))
    assert all(sims.name[::6*num].values==hosts.index.values)
    assert np.all(sims.state.values.reshape(len(hosts),6,num)==np.arange(6)[None,:,None])
def response(col='recovered',pair=3,tilt=0,part=0):
    mats=np.zeros((len(hosts),4,4))
    mats[:,0,0]=1
    for k,idx in enumerate([1,2,pair],1):
        t=sims[sims.state==idx]
        W=np.ones(len(t))
        if tilt:
            for j in (1,2):
                W*=np.nan_to_num(t[f'm{j}'].values.astype(float)**tilt,nan=1)
        Y=t[col].values.reshape(len(hosts),num)
        W=W.reshape(Y.shape)
        if part==1:W[:,num//2:]=0
        if part==2:W[:,:num//2]=0
        for y in range(4):
            if (y&k)==y:
                # A small half-count regularizes possible outcomes only.
                mats[:,y,k]=((W*(Y==y)).sum(axis=1)+.5*W.mean(axis=1))
        mats[:,:,k]/=mats[:,:,k].sum(axis=1,keepdims=True)
    return mats
def labels(fit='nom',search='joint'):
    tab=pr[(pr.fit==fit)&(pr.search==search)].set_index('name').reindex(hosts.index)
    z=tab[['p0','pA','pB','pAB']].to_numpy()
    z[np.isnan(z[:,0])]=[1,0,0,0]
    return z
def quant(X,w):
    o=np.argsort(X)
    return np.interp([.025,.16,.5,.84,.975],np.cumsum(w[o])-.5*w[o],X[o])
def sampler(seed=20261228,order=15):
    z=qmc.Sobol(3,scramble=True,seed=seed).random_base2(order)
    b=beta.ppf(z[:,0],4,105);q=beta.ppf(z[:,1],9,70);p=z[:,2]
    lw=-beta.logpdf(b,4,105)-beta.logpdf(q,9,70)
    return b,q,p,lw
def infer(tag,C,Z,mask=None,prior='flat',slope=0.,seed=20261228):
    if mask is None:mask=np.ones(len(hosts),bool)
    C=C[mask];Z=Z[mask];sel=hosts[mask]
    b,q,p,lw=sampler(seed)
    if prior=='jeffreys':
        for rate in (p,b,q):lw-=.5*np.log(rate*(1-rate))
    if prior=='skeptical':
        lw-=.5*(logit(p)-logit(q))**2+np.log(p*(1-p))
    # Approximate a continuous Fe/H adjustment by discrete rounded log-odds shifts.
    adj=(np.round(np.clip(sel.feh.values,-.6,.6)*10)/10)*slope*np.log(10.)
    weights=np.empty((len(b),4)); base=lw.copy()
    # Draw complete classifications first. Separately normalize each posterior.
    # This avoids interpreting probability-of-membership outputs as likelihoods.
    uncertain=np.max(Z,axis=1)<1-1e-12
    k=256
    u=qmc.Sobol(max(1,int(uncertain.sum())),scramble=True,seed=seed+22).random_base2(8)
    ids=(u[:,:uncertain.sum(),None]>Z[uncertain].cumsum(axis=1)).sum(axis=2)
    paths,count=np.unique(ids,axis=0,return_counts=True)
    imputed=np.zeros((len(b),len(count)))
    for shift in np.unique(adj):
        ix=(adj==shift)
        bb=expit(logit(b)+shift);qq=expit(logit(q)+shift);pp=expit(logit(p)+shift)
        weights[:]=np.c_[(1-bb)*(1-qq),(1-bb)*qq,bb*(1-pp),bb*pp]
        certain=ix&~uncertain
        data=C[certain,Z[certain].argmax(axis=1),:]
        for j in range(0,len(data),48):
            base+=np.log(weights@data[j:j+48].T).sum(axis=1)
        for j in np.flatnonzero(ix[uncertain]):
            mat=C[uncertain][j];logprob=np.log(weights@mat.T)
            imputed+=logprob[:,paths[:,j]]
    imputed+=base[:,None]
    w=np.exp(imputed-logsumexp(imputed,axis=0))@(count/k)
    w/=w.sum()
    res=dict(case=tag,N=len(sel),Aonly=Z[:,1].sum(),Bonly=Z[:,2].sum(),AB=Z[:,3].sum(),
             Pr_enhance=w@(p>q),Pr_gap_majority=w@(p<.5),ess=1/np.sum(w*w))
    for label,arr in dict(R=p/q,A_given_B=p,A_without_B=q,B=b,gap=1-p,joint_gap=(1-p)*b).items():
        for suffix,val in zip(('025','16','50','84','975'),quant(arr,w)):
            res[label+'_'+suffix]=val
    if tag in ['baseline','early_bright','solar_mass','metallicity','skeptical','no4203']:
        rng=np.random.default_rng(seed)
        idx=rng.choice(len(w),size=8192,p=w)
        np.savez_compressed(rp/(tag+'.npz'),B=b[idx],A_without_B=q[idx],A_given_B=p[idx],R=p[idx]/q[idx])
    return res
def tabs():
    E=response();fixed=labels()
    f=pd.read_csv(rp/'flex.csv',dtype={'name':str}).set_index('name')
    def refresh(z):
        z=z.copy()
        z[hosts.index.get_indexer(f.index)]=f[['p0','pA','pB','pAB']].to_numpy()
        return z
    Z=refresh(fixed)
    pd.DataFrame(Z,index=hosts.index,columns='p0 pA pB pAB'.split()).to_csv(rp/'memberships.csv')
    # 12 local refits. The RV and 10% screens happen to recover the same
    # class-eligible signals there. Check before applying the same labels.
    for key in ['rv','tight']:
        assert np.allclose(labels(search=key),fixed)
    K=Z.copy(); K[hosts.index.get_indexer(['136925','156668','24040','3765'])]=[1,0,0,0]
    assert np.allclose(labels(search='known')[~hosts.index.isin(['136925','156668','24040','3765'])],fixed[~hosts.index.isin(['136925','156668','24040','3765'])])
    result=[]
    def include(label,r=E,z=Z,mask=None,**kw):
        result.append(infer(label,r,z,mask,**kw))
        print(label,'R, P(>1), ESS',*[round(result[-1][k],3) for k in ('R_50','Pr_enhance','ess')],flush=True)
    include('baseline')
    include('fixed',z=fixed)
    include('repeat',z=refresh(labels('check')),seed=99702)
    include('early_bright',mask=(hosts.bright==1).values)
    include('CLS_assigned',mask=(hosts.in342==1).values)
    include('solar_mass',mask=hosts.M.between(.9,1.1).values)
    include('remove_binary_trend',mask=((hosts.stellar==0)&(hosts.trend==0)).values)
    for star in ['4203','114783','141399']:
        include('no'+star,mask=(hosts.index!=star))
    include('remove_main_pairs',mask=(~hosts.index.isin(['114783','141399'])))
    include('known_only',z=K)
    include('double_ast_errors',z=labels('wide'))
    include('tight_period',response(col='tight'),Z)
    include('RV_screen',response(col='rv_only'),Z)
    include('independent_poles',response(pair=5))
    include('lower_masses',response(tilt=-.5))
    include('higher_masses',response(tilt=.5))
    include('Jeffreys',prior='jeffreys')
    include('skeptical',prior='skeptical')
    include('metallicity',slope=1.5)
    include('first_half',response(part=1))
    include('second_half',response(part=2))
    include('solar_metallicity',mask=(hosts.feh.abs()<=.1).values)
    include('solar_mass_adjusted',mask=hosts.M.between(.9,1.1).values,slope=1.5)
    include('bright_adjusted',mask=(hosts.bright==1).values,slope=1.5)
    include('bright_skeptical',mask=(hosts.bright==1).values,prior='skeptical')
    include('solar_skeptical',mask=hosts.M.between(.9,1.1).values,prior='skeptical')
    pd.DataFrame(result).to_csv(rp/'estimates.csv',index=False)
    ans=[]
    for col in ('recovered','rv_only','tight'):
        for st,d in sims.groupby('state'):
            hist=np.bincount(d[col],minlength=4)
            ans.append([col,st,len(d),*hist,*(hist/len(d)),d.null_trigger.sum() if st==0 and col=='recovered' else ''])
    pd.DataFrame(ans,columns='method state n neither first second both f0 f1 f2 f3 null_triggers'.split()).to_csv(rp/'recovery.csv',index=False)
    nd=pd.DataFrame({'name':hosts.index})
    for i,t in enumerate(names):
        for j,u in enumerate(names):nd[t+'_given_'+u]=E[:,i,j]
    nd.to_csv(rp/'responses.csv',index=False)
    # Under independence, fix the actual stars with high B membership and
    # use a plug-in comparison fraction. Condition on B recovery for each host.
    rows=[]
    for subset,mask in [('all',np.ones(len(hosts),bool)),('early',hosts.bright.values==1)]:
        candidates=mask&((Z[:,2]+Z[:,3])>.5)
        for slope in [0.,1.5]:
            q0=result[0 if slope==0 else next(i for i,t in enumerate(result) if t['case']=='metallicity')]['A_without_B_50']
            q=expit(logit(q0)+slope*hosts.feh.to_numpy()*np.log(10))
            prob=q*E[:,3,3]/((1-q)*E[:,2,2]+q*(E[:,2,3]+E[:,3,3]))
            d=np.array([1.])
            for v in prob[candidates]:d=np.convolve(d,[1-v,v])
            n=int(sum((Z[:,3]>.5)&mask))
            rows.append((subset,slope,candidates.sum(),n,prob[candidates].sum(),d[n:].sum()))
    pd.DataFrame(rows,columns='subset slope Bhosts paired expected tail'.split()).to_csv(rp/'predictive.csv',index=False)
if __name__=='__main__':
    setup();tabs()
