"""Design forecasts. The survey forecasts are conditional, NOT new detections."""
from rates import *
from scipy.stats import norm

def strata():
    w=pd.read_csv('results/windows.csv',dtype={'name':str}).set_index('name')
    w['bv']=pd.read_csv('data/early_bright.csv',dtype={'name':str}).set_index('name').BV
    fg=pd.read_csv('four/fgk_bins.csv')
    pc=1000/w.plx
    out=[]
    for a,b in zip([0,15,30,50,75],[15,30,50,75,100]):
        dist=(pc>a)&(pc<=b)
        for x,y in zip([.40,.58,.82],[.58,.82,1.40]):
            mask=dist&(w.bv>=x)&(w.bv<y)
            d=fg[(fg.lo_bv==x)&(fg.lo_pc>=a)&(fg.hi_pc<=b)]
            weights=(mask.to_numpy().astype(float)+10*dist.to_numpy()/dist.sum())/(mask.sum()+10)
            out.append((b,x,int(d.n.sum()),int(d.n_tight.sum()),int(mask.sum()),weights))
    return out,w.index

def mapped(d,kind,ss,ids):
    sub=d.set_index('name').loc[ids]
    C=mat(sub,kind,smooth=0)
    return np.einsum('di,ijk->djk',np.vstack([s[-1] for s in ss]),C)

def weights(b,q,p):return np.array([(1-b)*(1-q),(1-b)*q,b*(1-p),b*p])

def simulation(n,pr,score,rng,m=50000):
    tot=np.zeros(m)
    for count,p,s in zip(n,pr,score):
        if count>0:tot+=rng.multinomial(count,p/p.sum(),size=m)@s
    return tot

def test(C,N,p0,q,alts,seed,tied=True,b=.04):
    # Score for a change in p, orthogonal to nuisance b and q.
    zero=weights(b,q,p0)@C
    db=np.array([q-1,-q,1-p0,p0])@C
    dq=np.array([b-1,1-b,0,0])@C
    dp=np.array([0,0,-b,b])@C
    if tied:dq+=dp
    scale=np.sqrt(N[:,None]/np.maximum(1e-18,zero))
    Z=np.stack([db,dq],axis=2)
    coeff=np.linalg.lstsq((Z*scale[:,:,None]).reshape(-1,2),(dp*scale).ravel(),rcond=1e-10)[0]
    s=(dp-Z@coeff)/np.maximum(zero,1.e-18)
    rng=np.random.default_rng(seed)
    s0=simulation(N,zero,s,rng)
    for alt in alts:
        s1=simulation(N,weights(b,q,alt)@C,s,rng)
        direction=1 if alt>p0 else -1
        threshold=np.quantile(direction*s0,1-norm.sf(3),method='higher')
        cut5=np.quantile(direction*s0,.95,method='higher')
        yield dict(b=b,q=q,p0=p0,p=alt,R=alt/q,expected_correct_or_flagged=(N@(C[:,3,3]))*b*alt,
                   expected_other_flags=N@((weights(b,q,alt)@C)[:,3]-C[:,3,3]*b*alt),
                   alpha3=np.mean(direction*s0>threshold),power3=np.mean(direction*s1>threshold),
                   power05=np.mean(direction*s1>cut5),sd_null=np.std(s0),z_mean=(s1.mean()-s0.mean())/max(np.std(s0),1e-12))

def main():
    ss,ids=strata()
    counts=np.array([s[2] for s in ss])
    meta=pd.DataFrame([s[:5] for s in ss],columns=['max_pc','min_bv','N','N_tight','CLS'])
    assert counts.sum()==14330
    allg=read('response.csv.gz');g=allg[allg['case']=='main']
    df=pd.concat([g,read('small_response.csv.gz')],ignore_index=True)
    records=[];tables=[];counter=0
    for (case,arm),d in df.groupby(['case','arm'],sort=False):
        for kind in ('c','r'):
            cm=mapped(d,kind,ss,ids)
            z=meta.copy();z['test']=case;z['arm']=arm;z['matrix']=kind
            for i in range(4):
                for j in range(4):z[f'C{i}{j}']=cm[:,i,j]
            tables.append(z)
            for selection in ['50pc','100pc','tight','half']:
                if selection=='50pc':n=counts*(meta.max_pc.to_numpy()<=50)
                elif selection=='100pc':n=counts
                elif selection=='tight':n=meta.N_tight.to_numpy()
                else:n=np.round(.5*counts).astype(int)
                if selection!='100pc' and arm not in ['HG','HGR']:continue
                if selection in ['tight','half'] and (case!='main' or kind=='r'):continue
                ctrls=[('association',.10,.10,[.05,.2,.3,.5],True)]
                if case=='main' and selection=='100pc':ctrls.append(('gap',.9,.1,[.5,.95],False))
                if case=='compact' and selection=='100pc':ctrls.append(('association',.25,.25,[.125,.5,.75],True))
                for tag,p0,q,alts,tied in ctrls:
                    counter+=1
                    for result in test(cm,n,p0,q,alts,8729+counter,tied):
                        records.append(dict(band=case,arm=arm,matrix=kind,selection=selection,test=tag,N=n.sum(),C_AB=(n@cm[:,3,3])/n.sum(),**result))
    pd.concat(tables,ignore_index=True).to_csv(root/'strata.csv',index=False)
    out=pd.DataFrame(records)
    out.to_csv(root/'forecast.csv',index=False)
    print(out[(out.selection=='100pc')&(out.arm.isin(['HG','HGR']))&(out.q==.1)&(out.p==.5)&(out.test=='association')].round(5).to_string(index=False))
if __name__=='__main__': main()
