"""Conditional risk of fitting an AL zero point directly to each target."""
from simulation import *
from orbit_check import prediction,rowargs
DAYS=[Y,385.2]
ORDER=['raw','old','visits','target']
def loss():
    scans={k:a for k,a in out('scans').groupby('source_id')}
    compare=out('projection_checks').set_index(['sample','label'])
    rows=[]
    for typ,key in [('case','orbits'),('family','oa_elements')]:
        for r in out(key).to_dict('records'):
            s=scans[r['source_id']]
            t=s.year_offset.values
            X=s[['east','north','mu_e','mu_n','pf']].values
            y=prediction(t,X,*rowargs(r))
            def reduced(M):
                v=y-M@np.linalg.lstsq(M,y,rcond=None)[0]
                return v@v
            ref=reduced(X)
            remain=reduced(np.c_[X,np.ones(len(t))])/ref
            v=compare.loc[typ,r['label']]
            delta=abs(remain-(1-v.C**2))
            assert delta<1.e-11
            rows.append(dict(source_id=r['source_id'],label=r['label'],sample=typ,C=v.C,loss=1.-remain,
                remains=remain,rms6=np.sqrt(ref*remain/len(s)),abs_difference=delta))
    save('target_loss',rows,16)
def single(a,repro,prior,checks):
    n=len(a)
    X,q,u,t,B,Z=geometry(a)
    span=np.ptp(t)
    sid=a.source_id.iloc[0]
    _,g=np.unique(a.group,return_inverse=True)
    def draw(seed,n):
        rng=np.random.default_rng([seed,int(sid)])
        signs=rng.choice([-1.,1.],size=(g.max()+1,n))[g]
        inc=np.arccos(rng.uniform(-1,1,n))
        om,w=rng.uniform(0,2*np.pi,(2,n))
        return signs,sky(inc,om,w).T
    signs,orbit=draw(SEED,N)
    signs0,_=draw(2026122691,999)
    def proj(y,mat=q):return y-mat@(mat.T@y)
    U,T=np.linalg.qr(proj(B,u))
    rmin=np.min(np.abs(T.diagonal(axis1=1,axis2=2)))
    assert rmin>1.e-9
    Z6=U.transpose(0,2,1).reshape(-1,n).copy()
    def fit(y,target):
        if target:y=proj(y,u)
        y2=np.sum(y*y,axis=0)
        z=((Z6 if target else Z)@y).reshape(len(GRID),4,-1)
        z2=np.einsum('ijk,ijk->ik',z,z)
        j=np.argmax(z2,axis=0)
        ratio=z2[j,np.arange(len(j))]/y2
        assert ratio.min()>=0 and ratio.max()<1
        return -.5*(n-9-int(target))*np.log1p(-ratio),GRID[j]
    const=proj(-np.ones((n,1)))
    lev=np.sqrt(1-(u*u).sum(1))[:,None]
    directions={}
    info=[]
    for day in DAYS:
        D=proj(B[GRID==day][0])
        coef=np.linalg.lstsq(D,const,rcond=None)[0]
        sig=np.linalg.svd(coef.reshape(2,2),compute_uv=False)
        V=D@coef/sig[0]
        c=(const.T@V).item()/np.linalg.norm(const)/np.linalg.norm(V)
        retained=(np.linalg.norm(proj(V,u))/np.linalg.norm(V))**2
        assert abs(1.-retained-c*c)<1.e-10
        assert np.linalg.norm(D.T@(const-D@coef))<1.e-8
        directions[day]={'random':D@orbit,'plus':V,'minus':-V}
        info.append(dict(source_id=sid,period=day,cmax=c,lost=c*c,projected_rms=np.std(V),
                   minor_ratio=sig[1]/sig[0],weakest_diag=rmin,span=span,year_pair=abs(1/Y-1/385.2)*span))
    rows=[]
    for method in METHODS:
        values=a[[method]].values
        offset=const*((const.T@values)/(const.T@const))
        d0=proj(values,u)/lev
        noise=proj(d0*signs)+offset
        blank=proj(d0*signs0)+offset
        for model in ORDER:
            target=model=='target'
            z=proj(a[[method+'_'+model]].values) if model in ['old','visits'] else 0.
            ref=blank-z
            base=noise-z
            cut=np.partition(fit(ref,target)[0],949)[949]
            false=np.mean(fit(base,target)[0]>cut)
            if not target:
                assert abs(prior[sid,method,model]-cut)<1.e-8
                if checks:np.testing.assert_allclose(false,repro.loc[(sid,method,model,0.,0.)].detected,atol=1.e-10)
            for day in DAYS:
                other=DAYS[1-DAYS.index(day)]
                for amp in [300.,600.]:
                    for shape,V in directions[day].items():
                        y=base+V*amp
                        rank,p=fit(y,target)
                        if checks and target:
                            s=np.c_[X,np.ones(n)]
                            w=np.c_[s,B[GRID==p[0]][0]]
                            def sse(D):
                                err=y[:,0]-D@np.linalg.lstsq(D,y[:,0],rcond=None)[0]
                                return err@err
                            assert abs(rank[0]+.5*(n-10)*np.log(sse(w)/sse(s)))<1.e-7
                        detection=rank>cut
                        close=abs(1/p-1/day)
                        good=detection&(close<=.5/span)
                        nearer=good&(close<abs(1/p-1/other))
                        if not target and shape=='random':
                            s=repro.loc[(sid,method,model,day,amp)]
                            assert abs(s.recovered-good.mean())<1.e-10 and abs(s.detected-detection.mean())<1.e-10
                        rows.append(dict(source_id=sid,batch=a.batch.iloc[0],method=method,model=model,shape=shape,
                             period=day,alpha=amp,threshold=cut,null=false,trials=N,detected=detection.mean(),
                             recovered=good.mean(),nearer=nearer.mean(),other=(good&~nearer).mean(),
                             exact=(good&(p==day)).mean()))
    return rows,info
def aggregate(a):
    ids=a.drop_duplicates('source_id').sort_values(['batch','source_id'])
    assert ids.batch.value_counts().to_dict()==dict(adjacent=33,outer=66)
    rng=np.random.default_rng(SEED+120)
    W=np.column_stack([rng.multinomial(n,np.repeat(1/n,n),size=A) for n in [33,66]])/99.
    ix=['method','period','alpha','shape']
    named=ORDER+['visits-raw','visits-old','visits-target','target-raw','old-target']
    rows=[]
    for key,z in a.groupby(ix):
        for evt in ['null','detected','recovered','nearer','other','exact']:
            mat=z.pivot(index='source_id',columns='model',values=evt).loc[ids.source_id,ORDER].values
            assert mat.shape==(99,4)
            r,o,v,t=mat.T
            B=np.c_[mat,v-r,v-o,v-t,t-r,o-t]
            ci=W@B
            for k,model in enumerate(named):
                lo,hi=np.quantile(ci[:,k],[.025,.975])
                rows.append(dict(zip(ix,key),model=model,event=evt,mean=B[:,k].mean(),lo=lo,hi=hi,
                                 adjacent=B[:33,k].mean(),outer=B[33:,k].mean()))
    return save('alignment_summary',rows)
def main():
    assert sha(R/'Alignment_plan.md')==(R/'Alignment_plan.sha256').read_text().split()[0]
    loss()
    base=out('simulation_inputs')
    stars=base[base.batch.isin(['adjacent','outer'])]
    pri=out('matched_thresholds').set_index(['source_id','method','model']).threshold.to_dict()
    old=out('matched_stars').query("background=='constant'").set_index(['source_id','method','model','period','alpha'])
    values=[];info=[]
    for j,(sid,a) in enumerate(stars.groupby('source_id')):
        b,i=single(a,old,pri,j<3)
        values.extend(b);info.extend(i)
        if j%10==0:print(j+1,sid,flush=True)
    report=save('alignment_geometry',info,16)
    print(report.groupby('period')[['cmax','lost','year_pair']].median())
    s=aggregate(save('alignment_stars',values))
    print(s[(s.method=='median')&(s.event=='recovered')&(s.alpha==600)].pivot(index=['period','shape'],
            columns='model',values='mean')[ORDER].round(4))
if __name__=='__main__':main()
