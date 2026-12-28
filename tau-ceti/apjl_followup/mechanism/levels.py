"""Isolate the common and differential offsets within one gate and saturation state."""
import numpy as np, pandas as pd
from scipy.stats import binom, spearmanr
from scans import ROOT, DATA, EXT, SKY, load, tab, read, save, TAU, pack, unpack
def ci(y):
    a=np.sort(np.asarray(y,float));n=len(a)
    if n==0:return [0]+[np.nan]*3
    j=int(binom.ppf(.025,n,.5))-1
    return (n,np.median(a),a[j] if j>=0 else np.nan,a[-j-1] if j>=0 else np.nan)
def central(x):
    n,b,l,h=ci(x)
    return dict(n=n,median=b,lo=l,hi=h)
def regression(h,y,f):
    X=np.column_stack((h,np.ones(len(y)),f-1.5))
    b=np.linalg.lstsq(X,y,rcond=None)[0]
    assert np.linalg.matrix_rank(X)==X.shape[1]
    p=np.linalg.lstsq(X[:,:6],y,rcond=None)[0]
    return dict(single=p[5],common=b[5],delta=b[6],first=b[5]-b[6]/2,second=b[5]+b[6]/2,
                rms=np.mean((y-X@b)**2)**.5)
def reduce(t,v,d):
    results=[]
    m=(d.gate==4)
    clean=~(v.peak|v.blend)
    # Use the reference initial five parameters throughout, refitting the sky
    # at visit level for every subset. Report accepted visits after each cut.
    masks={'all':np.ones(len(d),bool),'gate':m,'sat':m&d.sat,
           'strict':m&d.sat&(d.af>1)&~((d.af==9)&(v.row.values[d.idx]==3))&clean.values[d.idx],
           'nosat':m&~d.sat,'avoid_CI':m&d.sat&(d.ci>=100)&(d.ci<1900),
           'low_rate':m&d.sat&(abs(v.rate.values[d.idx])<.8),
           'high_rate':m&d.sat&(abs(v.rate.values[d.idx])>=.8),
           'early':m&d.sat&(v.year.values[d.idx]<0),
           'late':m&d.sat&(v.year.values[d.idx]>=0)}
    summaries=[]
    for sel,mask in masks.items():
        nd=d[mask].groupby('idx').agg(n=('al','size'),y=('al','median'),acol=('colal','median'))
        a=v.join(nd).query('n>=5')
        if sel=='all':
            assert len(a)==len(v)
            np.testing.assert_allclose(a.orig,a.y,atol=2.e-6)
        for sid,u in a.groupby('sid',sort=False):
            x=u[SKY].values;f=u.fov.values;y=u.y.values
            if len(y)<(10 if sel in ['early','late','low_rate','high_rate'] else 20) or u.group.nunique()<(5 if sel in ['early','late','low_rate','high_rate'] else 10) or np.linalg.matrix_rank(np.c_[x,y*0+1,f])<7:continue
            res=regression(x,y,f)
            if sel=='all':assert abs(res['single']-t.offset[sid])<1e-4
            results.append(dict(sid=sid,source_id=t.source_id[sid],selection=sel,nccd=int(u.n.sum()),visits=len(u),**res))
            if sel in ['all','sat']:
                # Allow an unconstrained color response or two sky acceleration terms.
                for label,h in [('free_color',np.c_[x,u.acol]),('curve',np.c_[x,x[:,:2]*u.year.values[:,None]**2])]:
                    if np.linalg.matrix_rank(np.c_[h,np.ones(len(y)),f])==h.shape[1]+2:
                        b=np.linalg.lstsq(np.c_[h,y*0+1,f-1.5],y,rcond=None)[0]
                        results.append(dict(sid=sid,source_id=t.source_id[sid],selection=sel+'_'+label,
                            nccd=int(u.n.sum()),visits=len(u),single=np.linalg.lstsq(np.c_[h,np.ones(len(y))],y,rcond=None)[0][-1],
                            common=b[-2],delta=b[-1],first=b[-2]-.5*b[-1],second=b[-2]+.5*b[-1]))
    r=save('levels',results)
    f=tab(EXT/'data/pairs.tsv').query("method=='median'")
    a=r[r.selection=='all'].merge(f,on='source_id',suffixes=('','_prev'),validate='1:1')
    assert len(a)==471
    np.testing.assert_allclose(a.common,a.common_prev,atol=2.e-5)
    np.testing.assert_allclose(a.delta,a.contrast,atol=2.e-5)
    withmeta=r.merge(t.drop(columns=['source_id','visits']),on='sid',validate='m:1')
    for sel,z in withmeta[withmeta.role!='case'].groupby('selection'):
        for band,u in list(z.groupby('band'))+[('range',z[(z.G>=2.81)&(z.G<=3.81)]),('below4',z[z.G<4])]:
            for key in ['common','delta','first','second','single']:
                if len(u):
                    summaries.append(dict(selection=sel,band=band,quantity=key,nccd=u.nccd.sum(),negative=(u[key]<0).sum(),
                                        visits=u.visits.sum(),**central(u[key])))
    s=save('levels_summary',summaries)
    print(s.query('selection=="sat" and quantity in ["common","delta"]').round(2).to_string(index=False))
    print(withmeta[(withmeta.source_id==TAU)&(withmeta.selection!='all')][['selection','nccd','visits','single','common','delta','first','second']].round(2).to_string(index=False))
    return withmeta
def huber(X,y):
    u=np.linalg.lstsq(X,y,rcond=None)[0]
    delta=150. # microarcseconds, fixed for every magnitude model
    for j in range(150):
        w=np.minimum(1.,delta/np.maximum(1e-6,abs(y-X@u)))**.5
        b=np.linalg.lstsq(X*w[:,None],y*w,rcond=None)[0]
        if np.max(abs(X@(b-u)))<1.e-6:return b
        u=b
    return u
def predict(a):
    out=[]
    for sel in ['sat','strict','sat_free_color','sat_curve','consistent','one_peak']:
        sel0=sel if sel not in ['consistent','one_peak'] else 'sat'
        q=a[(a.selection==sel0)&(a.G<5)&(a.role=='field')].copy()
        print(sel,'below 5',len(q),'G_ipd and nu missing',q.g_model.isna().sum(),q.nu.isna().sum())
        q=q[np.isfinite(q.g_model+q.nu)]
        if sel=='consistent':q=q[abs(q.G-q.g_model)<.1]
        if sel=='one_peak':q=q[(q.multipeak_n==0)&(q.blend_n==0)&(abs(q.G-q.g_model)<.1)]
        case=a[(a.source_id==TAU)&(a.selection==sel0)]
        test=pd.concat([q,case],ignore_index=True)
        for var in ['g_model','G']:
            g=test[var].values-4.
            u=test.nu.values-1.5
            B=np.c_[np.ones(len(g)),u,u*u]
            # Solve on other stars. The quadratic term is a diagnostic, not a claim
            # that DPAC solved a quadratic here or that a quadratic suffices.
            blocks={'color':B,'line':np.c_[B,g],'curve':np.c_[B,g,g*g],
                    'spline':np.column_stack([B,g]+[np.maximum(g-c,0.) for c in (-1.,-.5,0.,.5)])}
            for key in ['common','delta','single']:
                y=test[key].values
                z=test[['source_id','sid','role','G','band','fold']].copy().assign(selection=sel,quantity=key,var=var,obs=y)
                for name,X in blocks.items():
                    pred=np.empty(len(y))
                    for j in range(6):
                        use=(test.role.values=='field')&(test.fold.values!=j)
                        held=(~use)&(test.role.values=='field') if j!=5 else (test.role.values=='case')
                        pred[held]=X[held]@huber(X[use],y[use])
                    z[name]=pred
                out.append(z)
    p=save('held_magnitude',pd.concat(out,ignore_index=True))
    return summarize(p)

def summarize(p):
    records=[]
    for (sel,key,var),q in p[p.role=='field'].groupby(['selection','quantity','var']):
        for name,base in [('line','color'),('curve','line'),('spline','line'),('spline','curve')]:
            y=abs(q.obs-q[name]);y0=abs(q.obs-q[base])
            rec=central(y0-y)
            records.append(dict(selection=sel,quantity=key,var=var,model=name,baseline=base,aad0=np.median(y0),
                            aad=np.median(y),better=(y<y0).sum(),rho=spearmanr(q[name],q.obs)[0],**rec))
    r=save('held_summary',records)
    print(r.query('selection=="sat" and var=="g_model" and quantity!="single"').round(2).to_string(index=False))
    print(p.query('role=="case" and selection=="sat" and var=="g_model"')[['quantity','obs','line','curve','spline']].round(1))
if __name__=='__main__':
    t,v,d=read()
    print(t[t.role!='case'].groupby('band')[['G','g_model','nu','g_std']].median())
    predict(reduce(t,v,d))
