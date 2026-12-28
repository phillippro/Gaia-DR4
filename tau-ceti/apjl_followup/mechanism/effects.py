"""What predicts the differences between CCDs within one pass of a star?

Fit separate detector responses. A free shift per visit is removed from both
the data and predictions. There is no estimate here of a common-mode shift.
"""
from focal import joined,sample_ccd,central
from scans import *

def basis(t,phase='archive'):
    g=np.clip(t.g_ipd.to_numpy()-3.8,-2.,1.4)
    c=(t.nu.to_numpy()-1.5)/.2
    u=(t.mu.to_numpy()-995.)/980.
    tm=t.year.to_numpy()/2.75
    r=t.rate.to_numpy()
    ci=t.ci.to_numpy()
    p=t.phase.to_numpy()
    if phase=='proxy':p=p-t.r.to_numpy()/58920.  # sensitivity only. Uses the dependent quantity!
    v=np.column_stack([np.exp(-np.maximum(ci,0.)/scale) for scale in (10.,100.,2000.)])
    b=np.column_stack([np.sin(2*np.pi*p),np.cos(2*np.pi*p)])
    v=(v-v.mean(0))/v.std(0)
    # The models below predict relative positions. They are not AGIS calibrations.
    terms={'hardware':np.ones((len(g),1)),'mag':np.c_[g,g*g],'color':np.c_[c,c*c,g*c],
        'ac_column':np.c_[u,u*u,u*g],'epoch':np.c_[tm,tm*tm,g*tm,(tm>0).astype(float)],
        'ac_rate':np.c_[r,r*r,g*r,g*r*r],'phase':np.c_[b,b*g[:,None],np.sin(4*np.pi*p),np.cos(4*np.pi*p)],
        'injection':np.c_[v,v*g[:,None]]}
    return terms

def fits(q,phase='archive',lam=30.):
    t=q.sort_values(['cell','sid','idx']).reset_index(drop=True)
    b=basis(t,phase)
    labels=np.repeat(list(b),[v.shape[1] for v in b.values()])
    X=np.column_stack(list(b.values()))
    valid=np.isfinite(X).all(axis=1)
    assert valid.all() and t.r.notna().all()
    models=dict(detector=['hardware'],quadratic=['hardware','mag'],complete=list(b))
    for name in list(b)[1:]:models['without_'+name]=[v for v in b if v!=name]
    # Include the magnitude-dependent interactions in their corresponding group.
    # Remove *all* magnitude terms in a separate test. Compare directly against
    # the complete model, never the same stars that fitted it.
    masks={name:np.where(np.isin(labels,blocks))[0] for name,blocks in models.items()}
    colg=[1,2,5,8,11,15,16,19,20,26,27,28]
    # verify exact positional indexing in no_magnitude test
    assert X.shape[1]==29 and np.allclose(X[:,19],X[:,17]*X[:,1]) and np.allclose(X[:,26],X[:,23]*X[:,1])
    masks['no_magnitude']=np.setdiff1d(np.arange(X.shape[1]),colg)
    masks['linear']=np.array([0,1])
    masks['no_quadratic']=np.delete(np.arange(X.shape[1]),2)
    masks['no_harmonic2']=np.setdiff1d(np.arange(X.shape[1]),[21,22])
    y=t.r.to_numpy()
    # Robust caps for the training targets only. Report untrimmed predictions.
    yf=np.clip(y,-5000.,5000.)
    folds=t.fold.to_numpy()
    cells=t.cell.to_numpy()
    # Small ridge fits for every cell / omitted star-fold combination.
    P=np.zeros((len(X),len(masks)))
    boundaries=np.r_[0,1+np.where(np.diff(cells)!=0)[0],len(t)]
    assert len(boundaries)==t.cell.nunique()+1 and len(boundaries) in (125,109)
    for i in range(len(boundaries)-1):
        lo,hi=boundaries[i:i+2]
        x=X[lo:hi];z=yf[lo:hi]
        xx=x.T@x+np.diag(np.r_[1.,np.repeat(lam,X.shape[1]-1)])
        xy=x.T@z
        for part in range(5):
            hold=np.flatnonzero(folds[lo:hi]==part)
            if len(hold)==0:continue
            h=x[hold]
            xx1=xx-h.T@h
            xy1=xy-h.T@z[hold]
            coef=np.zeros((X.shape[1],len(masks)))
            for j,ix in enumerate(masks.values()):
                coef[ix,j]=np.linalg.solve(xx1[np.ix_(ix,ix)],xy1[ix])
            P[lo+hold]=h@coef
    p=pd.DataFrame(P,columns=list(masks))
    p-=p.groupby(t.idx).transform('mean')
    assert np.max(np.abs(p.groupby(t.idx).mean().values))<1.e-5
    e2=(p-y[:,None])**2
    e2['none']=y**2
    z=e2.groupby(t.sid).mean()**.5
    z=z.join(t[['sid','stage','source_id','G']].drop_duplicates().set_index('sid'))
    compare=[('none','complete'),('none','detector'),('detector','linear'),('linear','quadratic')]+[(k,'complete') for k in masks if k!='complete']
    results=[]
    for stage,g in list(z.groupby('stage'))+[('all',z)]:
        for a,bname in compare:
            gain=g[a]-g[bname]
            results.append(dict(stage=stage,base=a,model=bname,before=g[a].median(),after=g[bname].median(),
                         better=(gain>0).sum(),**central(gain)))
    return z.reset_index(),pd.DataFrame(results)

def main():
    c=joined(*read())
    print('Injection TDI',np.percentile(c.ci,[0,.1,1,50,99,99.9,100]))
    records=[];stars=[]
    for name,strict,phase,lam in [('main',False,'archive',30.),('larger_ridge',False,'archive',100.),
                          ('strict',True,'archive',30.),('phase_proxy',False,'proxy',30.)]:
        q=sample_ccd(c,strict).query('role=="field"')
        r,s=fits(q,phase,lam)
        records.append(s.assign(selection=name))
        stars.append(r.assign(selection=name))
        print(name,len(q),len(r),flush=True)
        print(s.query('stage=="all" and model=="complete"')[['base','better','median','lo','hi']].round(2).to_string(index=False))
    save('effects',pd.concat(records,ignore_index=True))
    save('effects_stars',pd.concat(stars,ignore_index=True))
if __name__=='__main__':main()
