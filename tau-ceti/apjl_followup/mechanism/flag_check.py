"""Count IPD diagnostics, then compare common visits and stars with extra masks removed."""
from scans import *
from mapping import linked
from levels import regression
from curves import fit
from external import matrix,huber

def flags(t,v,d):
    a=linked(t,v,d).copy().reset_index(drop=True)
    a['ast']=np.full(len(a),-1)
    for (role,k),z in t[t.sid.isin(a.sid)].groupby(['role','batch']):
        src=packet(k,role)
        for r in z.itertuples():
            m=a[a.sid==r.sid]
            ids=v.transit_id[m.idx.unique()]
            f=src[r.source_id].set_index('transit_id').loc[ids]
            y=array(f.ccd_proc_flags).astype(int)
            s=pd.Series(np.arange(len(ids)),index=m.idx.unique())
            a.loc[m.index,'ast']=y[s.loc[m.idx].values,m.af.values-1]
    assert (a.ast>=0).all()
    a['all_1']=a.flags1.astype(int)&65535
    a['all_2']=a.flags2.astype(int)&65535
    a['discrepant']=(a.ast&65535)!=a.all_1
    out=[]
    for j in [1,2]:
        for bit in range(16 if j==1 else 9):
            a['bit%d_%d'%(j,bit)]=(a['all_%d'%j]&(1<<bit))>0
    dics=[k for k in a if k.startswith('bit')]+['discrepant']
    a['sample']=np.select([a.sid==0,a.role=='case',a.role=='control',a.G<4,a.G<5],
                       ['tau','other_cases','controls','bright','4-5'],'5-6')
    a['afgroup']=np.where(a.af==1,'AF1','AF2-9')
    for (label,j),g in a.groupby(['sample','afgroup']):
        out.append(dict(sample=label,af=j,windows=len(g),n=g.sid.nunique(),**{k:int(g[k].sum()) for k in dics}))
    table=save('flag_counts',out)
    print(table[['sample','af','windows','bit1_4','bit1_6','bit1_13','bit1_15','bit2_2','bit2_6','discrepant']].to_string(index=False),flush=True)
    return a

def tests(a,v,t):
    z=a[a.sat&(((a.role=='field')&(a.G<5))|(a.sid==0))].copy()
    full=z.af>1
    # Bits 6, 8, 9 of the first word are retained. Code 7 denotes seven or
    # more discarded samples. Bits 3..5 in the second word are the count.
    nominal=(full&((z.all_1&(~(64|256|512)&65535))==0)&((z.all_2&(~56&65535))==0)&
            (~z.discrepant)&(z.gateflags==0)&~z.peak&~z.blend)
    bg=z.bg.between(z.bg.quantile(.1),z.bg.quantile(.9))
    tags=[('all',np.ones(len(z),bool)),('unbinned',full),('profile',full&~z.bit2_2),
          ('fitted_sky',full&~z.bit2_6),('nominal',nominal),('middle_bg',nominal&bg),('middle_ci',nominal&z.ci.between(100,1899))]
    total=z.groupby('idx').agg(base=('al','median'),n0=('al','size'))
    out=[];coll=[]
    for label,keep in tags:
        q=z[keep].groupby('idx').agg(sub=('al','median'),n1=('al','size'))
        w=q[q.n1>=5].join(total).join(v)
        rows=[]
        for sid,g in w.groupby('sid'):
            X=g[SKY].to_numpy();f=g.fov.to_numpy()
            if len(g)<20 or g.group.nunique()<10 or np.linalg.matrix_rank(np.c_[X,np.ones(len(g)),f])<7:continue
            for choice in ('base','sub'):
                y=g[choice].values
                r=regression(X,y,f)
                rows.append(dict(sample=label,sel=choice,sid=sid,source_id=t.source_id[sid],g_model=t.g_model[sid],nu=t.nu[sid],visits=len(g),
                        windows=int(g.n1.sum()) if choice=='sub' else int(g.n0.sum()),**r))
        b=pd.DataFrame(rows);coll.append(b)
        names=['first','second','common','delta']
        for choice,h in b.groupby('sel'):
            q=h[h.sid!=0]
            tau=h[h.sid==0]
            X=matrix(q.g_model,q.nu)
            for k in names:
                coef=huber(X,q[k].to_numpy())
                summary=dict(sample=label,sel=choice,quantity=k,stars=len(q),windows=q.windows.sum(),visits=q.visits.sum(),slope=coef[-1])
                if len(tau):
                    summary.update(tau=tau[k].iloc[0],tau_n=tau.windows.iloc[0],tau_v=tau.visits.iloc[0],
                           prediction=(matrix(tau.g_model,tau.nu)@coef)[0])
                out.append(summary)
    summary=save('flag_tests',out)
    s=save('flag_stars',pd.concat(coll,ignore_index=True))
    print(summary.query('quantity in ["common","second"]').round(1).to_string(index=False))
    m=s[(s['sample']=='all')&(s.sel=='sub')].set_index('sid')
    orig=load('levels').query('selection=="sat"').set_index('sid')
    np.testing.assert_allclose(m[names],orig.loc[m.index,names],atol=1.e-5)
if __name__=='__main__':
    t,v,d=read()
    tests(flags(t,v,d),v,t)
