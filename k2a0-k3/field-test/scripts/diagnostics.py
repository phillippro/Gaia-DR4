"""Field diagnostics kept separate from the predictive model comparison."""
from validate import ROOT, OUT, m, np, extra, json
from controls import design
import pandas as pd
from scipy.linalg import orth

def fraction(t,a,u,X,Y):
    # Fractional residual sum-of-squares reduction after the same projected sine fit.
    q=orth(X/u[:,None],rcond=1e-9)
    r=Y/u
    r=r-q@(q.T@r)
    z=2*np.pi*t/41.12
    D=np.column_stack([s(a)*f(z)/u for s in (np.sin,np.cos) for f in (np.cos,np.sin)])
    D-=q@(q.T@D)
    h=orth(D,rcond=1e-9)
    power=np.sum((h.T@r)**2)
    return dict(power=power,frac=power/(r@r),rank=q.shape[1],rss=r@r)

def main():
    ref=pd.read_csv(OUT/'controls.csv')
    data=pd.read_csv(OUT/'control_visits.csv.gz')
    target=pd.read_csv(OUT/'target.csv')
    rows=[]
    for sid,q in data.groupby('source_id'):
        for mode in ['base','free']:
            X=design(q)
            ans=fraction(q.t.values,q.ang.values,np.hypot(q.se.values,.07),X[:,:9] if mode=='base' else X,q.y.values)
            rows.append(dict(source_id=sid,mode=mode,**ans))
    pd.DataFrame(rows).merge(ref[['source_id','use','samegate']],on='source_id').to_csv(OUT/'control_power.csv',index=False)
    results=[]
    for j in range(3):
        d=np.load(ROOT/f'work/alias/s3_{j}.npz')
        e=d['e'][:m.n]
        Y=d['r'][:m.n]*e
        X=d['W'][:m.n]*e[:,None]
        mix=target[['g8','g9','g11','g12']].values
        for name,A in [('base',X),('free',np.c_[X,extra]),('gate',np.c_[X,mix]),('both',np.c_[X,extra,mix])]:
            results.append(dict(chain=j,mode=name,**fraction(m.t,m.ang,e,A,Y)))
    pd.DataFrame(results).to_csv(OUT/'target_power.csv',index=False)
    df=pd.read_csv(OUT/'chosen.csv')
    b=df[(df.fold==-1)&(df['mode']=='free')]
    stars=ref[ref.use]
    cols=['s4','c4','s6','c6']
    out=[]
    for key in cols:
        out.append(dict(term=key,med=stars[key].median(),lo=stars[key].min(),hi=stars[key].max(),
                        triple=b[b.k==3][key].iloc[0],quad=b[b.k==22][key].iloc[0]))
    pd.DataFrame(out).to_csv(OUT/'coefficients.csv',index=False)
    # Leave one reference star out to measure sensitivity of the field scale.
    from controls import robust
    loo=[]
    for idx in stars.index:
        p=robust(stars.drop(index=idx))
        row={'excluded':stars.loc[idx,'source_id']}
        for key in ['center_mas','sd_mas']:row.update({key+'_'+c:v for c,v in zip(cols,p[key])})
        loo.append(row)
    pd.DataFrame(loo).to_csv(OUT/'prior_loo.csv',index=False)
if __name__=='__main__':main()
