"""Estimate periodic CCD terms, compare against phase counts and recompute AL offsets."""
from effects import basis
from focal import joined,sample_ccd
from scans import *
from levels import regression, central
from external import matrix,huber
from scipy.stats import spearmanr
PITCH=58920. # microarcseconds, adequate for a first-moment check
def test_identity():
    u=(np.arange(16384)+.5)/16384.
    a,b=.003,-.001
    # True x = u - e(u), with de/du well below unity.
    for k in [-.01,0.,.01]:
        x=u-k-a*np.cos(2*np.pi*u)-b*np.sin(2*np.pi*u)
        out=x.copy()
        for i in range(10):out=x+k+a*np.cos(2*np.pi*out)+b*np.sin(2*np.pi*out)
        np.testing.assert_allclose(out,u,atol=1e-12)
        # Integrate a uniform grid in x, not the same grid in u.
        out=u.copy()
        for i in range(10):out=u+k+a*np.cos(2*np.pi*out)+b*np.sin(2*np.pi*out)
        z=2*np.pi*out
        np.testing.assert_allclose([np.mean(np.sin(z))/np.pi,-np.mean(np.cos(z))/np.pi],[a,b],atol=1e-12)
    print('Monotonic phase tests passed, including three constant offsets.')
def fitpredict(q):
    q=q.sort_values(['cell','sid','idx']).reset_index(drop=True)
    terms=basis(q)
    x=np.column_stack(list(terms.values()))
    phi=np.where(np.repeat(list(terms),[v.shape[1] for v in terms.values()])=='phase')[0]
    assert np.array_equal(phi,np.arange(17,23))
    p=q.phase.values*2*np.pi
    g=terms['mag'][:,0]
    assert np.allclose(x[:,phi[0]],np.sin(p))
    fold=q.fold.to_numpy().copy()
    fold[q.role.values=='case']=5
    train=fold<5
    A=np.zeros((len(q),2,6))
    y=np.clip(q.r.to_numpy(),-5000.,5000.)
    cells=q.cell.values
    cof={}
    for k in sorted(q.cell.unique()):
        j=np.flatnonzero(cells==k)
        u=x[j];w=y[j]
        df=fold[j]
        mats=[]
        for part in range(6):
            use=(df!=part)&(df<5)
            X=u[use]
            b=np.linalg.solve(X.T@X+np.diag(np.r_[1.,np.repeat(30.,x.shape[1]-1)]),X.T@w[use])
            mats.append(b[phi])
        cof[k]=np.array(mats)
    for k in sorted(q.cell.unique()):
        ix=np.flatnonzero(cells==k)
        other=k+100 if k<200 else k-100
        for j,key in enumerate([k,other]):
            A[ix,j,:]=cof[key][fold[ix]]
    for j,key in enumerate(['same','swap']):
        b1,a1,bg,ag,b2,a2=A[:,j,:].T
        a=a1+ag*g
        b=b1+bg*g
        sh=a*np.cos(p)+b*np.sin(p)
        s2=a2*np.cos(2*p)+b2*np.sin(2*p)
        q['vary_'+key]=sh
        q['both_'+key]=sh+s2
        q['pow_'+key]=a*a+b*b
        q['mom_'+key]=(a*np.sin(p)-b*np.cos(p))*PITCH/np.pi
        q['a_'+key]=a
        q['b_'+key]=b
        q['pred_'+key]=np.hypot(a,b)
        q['meas_a']=np.sin(p)*PITCH/np.pi
        q['meas_b']=-np.cos(p)*PITCH/np.pi
    return q
def measures(q,kind):
    results=[];table=[];maps=[]
    for stage,g in [('all',q)]+list(q.groupby('stage')):
        row=g.groupby(['sid','source_id','fold'])
        for key in ['same','swap']:
            u=row.agg(n=('idx','size'),num=('mom_'+key,'sum'),den=('pow_'+key,'sum'),
                      amplitude=('pred_'+key,'median'),mean_shift=('vary_'+key,'mean')).reset_index()
            table.append(u.assign(check=kind,stage=stage,predictor=key))
            m=g.groupby('cell')[[n for n in ['a_'+key,'b_'+key,'meas_a','meas_b']]].mean()
            p=m[['a_'+key,'b_'+key]].to_numpy().ravel()
            y=m[['meas_a','meas_b']].to_numpy().ravel()
            if key=='same':
                maps.append(m.assign(stage=stage,check=kind).reset_index())
            for part,h in [('all',u),('A',u[u.fold<=1]),('B',u[u.fold>=2])]:
                n=len(h)
                s=h.num.sum()/h.den.sum()
                z=(h.num-s*h.den)/h.den.sum()
                se=np.sqrt(np.sum(z*z)*n/(n-1.))
                results.append(dict(check=kind,stage=stage,part=part,predictor=key,n=n,ccds=h.n.sum(),
                        amplitude=h.amplitude.median(),signed=h.mean_shift.median(),density=s,conditional_se=se,
                        map_correlation=spearmanr(p,y)[0] if part=='all' else np.nan))
    return results,table,maps
def shifts(q,v,t):
    table=[]
    for method in ['median','mean']:
        c=q[['sid','idx','af','al']].copy()
        for name in ['vary_same','both_same','vary_swap']:c[name]=c.al-q[name]
        group=c.groupby('idx')[['al','vary_same','both_same','vary_swap']].agg(method)
        tmp=v.join(group,how='inner')
        for sid,g in tmp.groupby('sid'):
            x=g[SKY].values
            if len(g)<20 or g.group.nunique()<10 or np.linalg.matrix_rank(np.c_[x,np.ones(len(x)),g.fov])<7:continue
            z=t.loc[sid]
            for key in ['al','vary_same','both_same','vary_swap']:
                row=regression(x,g[key].values,g.fov.values)
                table.append(dict(sid=sid,source_id=z.source_id,role=z.role,G=z.G,stage='very' if z.G<2.81 else 'range' if z.G<3.81 else 'edge_mid',
                    method=method,recipe=key,**row))
    return pd.DataFrame(table)

def main():
    test_identity()
    t,v,d=read()
    c=joined(t,v,d)
    coefs=[];details=[];scores=[];sh=[];metrics=[]
    for name,strict in [('main',False),('strict',True)]:
        sub=sample_ccd(c,strict).query('G<5').copy()
        q=fitpredict(sub)
        for role,x in q.groupby('role'):
            if role=='field':
                r,l,m=measures(x,name)
                scores.extend(r);details.extend(l);coefs.extend(m)
        s=shifts(q,v,t)
        sh.append(s.assign(check=name))
        z=s[s.role=='field'].copy()
        for method,g in z.groupby('method'):
            base=g[g.recipe=='al'].set_index('sid')
            for key,u in g.groupby('recipe'):
                u=u.set_index('sid')
                for stage,h in [('all',u)]+list(u.groupby('stage')):
                    b=base.loc[h.index]
                    X=matrix(t.g_model.loc[h.index],t.nu.loc[h.index])
                    for col in ['common','delta','single','rms']:
                        change=b[col]-h[col]
                        metrics.append(dict(check=name,stage=stage,method=method,recipe=key,quantity=col,
                         before=b[col].median(),after=h[col].median(),change=change.median(),
                         abschange=abs(change).median(),curvature=huber(X,h[col].values)[-1] if stage=='all' else np.nan,
                         **central(abs(b[col])-abs(h[col]))))
        print(name,len(q),len(s),flush=True)
    sc=save('phase_moments',scores)
    save('phase_map',pd.concat(coefs,ignore_index=True))
    save('phase_by_star',pd.concat(details,ignore_index=True))
    ss=save('phase_refit',pd.concat(sh,ignore_index=True))
    a=save('phase_changes',metrics)
    ref=load('levels').query('selection=="sat"')
    b=ss.query('method=="median" and recipe=="al" and check=="main"').merge(ref,on='sid')
    assert len(b)==399
    np.testing.assert_allclose(b.common_x,b.common_y,atol=1.e-5)
    print(sc.query('check=="main" and part=="all"').round(3).to_string(index=False))
    print(a.query('check=="main" and recipe=="vary_same" and method=="median" and stage=="all"').round(2).to_string(index=False))
    print(ss.query('check=="main" and sid==0 and method=="median"')[['recipe','single','common','delta','rms']].round(1))
if __name__=='__main__':main()
