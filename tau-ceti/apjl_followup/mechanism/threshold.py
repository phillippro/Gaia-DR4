"""Describe the released saturation code with one empirical level per CCD.

This estimates a predictive threshold from counts. It cannot recover the mask
applied to each pixel, the electronics settings or a physical full-well capacity.
"""
from scans import *
from pixels import bg_charge,files,packages,vec
from mapping import linked
from masked import prep, solve, controls, summarize, detector, RESPONSE, GRID
from focal import vectorized_null
from scipy.stats import spearmanr

def extract(t,v,d):
    a=linked(t,v,d)
    a=a[(a.role=='field')&(a.af>=2)&(a.gateflags==0)&~a.peak&~a.blend&~a.disagree].copy()
    a=a[['source_id','idx','sid','unit','fov','G','fold','af','clip','peak_e','bg']].reset_index(drop=True)
    a['tid']=v.transit_id.values[a.idx]
    ids={(s,t,int(j)):i for i,(s,t,j) in enumerate(zip(a.source_id,a.tid,a.af))}
    assert len(ids)==len(a)
    vals=np.full((len(a),7),np.nan)
    for key,part in packages().items():
        if not key.startswith('bright_'):continue
        for rec in files(key,part):
            s=rec['source_id'];tid=rec['transit_id']
            n=(vec(rec,'n_samp_al')*vec(rec,'n_samp_ac'))[1:].astype(int)
            obs=vec(rec,'af19_samples');bounds=np.r_[0,n.cumsum()]
            for af in range(2,10):
                i=ids.get((s,tid,af))
                if i is None:continue
                x=obs[bounds[af-1]:bounds[af]]
                vals[i]=np.sort(x)[-7:][::-1]
        if int(key[-2:])%5==4:print('Counts read through',key,flush=True)
    assert np.isfinite(vals).all()
    np.testing.assert_allclose(vals[:,0],a.peak_e,atol=.001)
    for j in range(7):a['v'+str(j)]=vals[:,j]
    pack('ordered',a)
    return a

def threshold(q):
    # Descending values. For code k the interval is (sample k+1, sample k].
    code=q['clip'].to_numpy().astype(int)
    assert max(code)<=7
    a=q[['v%d'%j for j in range(7)]].to_numpy()
    ind=np.arange(len(a))
    low=np.where(code==7,-np.inf,a[ind,np.minimum(code,6)])
    hi=np.where(code==0,np.inf,a[ind,np.maximum(code-1,0)])
    valid=(low<hi)
    edges=np.r_[0.,low[valid&(low>0)],hi[valid&np.isfinite(hi)],500000.]
    edges=np.unique(edges)
    test=(edges[1:]+edges[:-1])*.5
    n=np.searchsorted(np.sort(low[valid]),test)-np.searchsorted(np.sort(hi[valid]),test)
    pick=np.flatnonzero(n==np.max(n))
    c=pick[len(pick)//2]
    assert np.sum(((a>=test[c]).sum(1)==code))==n[c]
    return dict(limit=test[c],left=edges[pick[0]],right=edges[pick[-1]+1],n=len(code),agree=n[c],tie=len(pick),
                lower_clips=int(np.sum((code>0)&(code<7))),zero=int(np.sum(code==0)),high=int(np.sum(code==7)))

def fit(q):
    out=[];controls=[];tab=[]
    q=q.copy()
    for name,mask in [('all',np.ones(len(q),bool)),('A',q.fold<=1),('B',q.fold>=2)]:
        sub=q[mask]
        levels={'all':threshold(sub)}
        for unit,g in sub.groupby('unit'):
            levels[unit]=threshold(g)
            z=g[(g.G<4)&(g['clip']==7)]
            levels[unit].update(peak=np.median(z.peak_e),peak_lo=z.peak_e.quantile(.1),peak_hi=z.peak_e.quantile(.9))
        out+= [dict(part=name,unit=i,**v) for i,v in levels.items()]
        if name=='all':continue
        test=q[~mask].copy()
        assert set(test.sid).isdisjoint(sub.sid)
        c=test['clip'].values
        a=test[['v%d'%j for j in range(7)]].to_numpy()
        for key,level in [('nominal',250000.),('global',levels['all']['limit']),('device',test.unit.map({u:d['limit'] for u,d in levels.items()}).values[:,None])]:
            label=(a>=level).sum(axis=1)
            controls.append(pd.DataFrame(dict(sid=test.sid,unit=test.unit,measured=c,predicted=label,model=key,part=name)))
    f=save('threshold_levels',out)
    d=pd.concat(controls,ignore_index=True)
    p=save('threshold_confusion',d.groupby(['model','part','measured','predicted']).size().rename('n').reset_index())
    for key,g in d.groupby('model'):
        for name,c in [('all',g),('partial',g[g.measured.between(1,6)]),('below_seven',g[g.measured<7]),
                  ('high',g[g.measured==7]),('zero',g[g.measured==0])]:
            e=c.predicted-c.measured
            j=c.assign(ok=(e==0)).groupby('sid').ok.mean()
            tab.append(dict(model=key,range=name,stars=len(j),n=len(e),hits=sum(e==0),accuracy=np.mean(e==0),
                       star_mean=j.mean(),within_one=np.mean(abs(e)<=1),bias=e.mean()))
    s=save('threshold_tests',tab)
    print(s[['model','range','stars','n','hits','accuracy','star_mean']].round(4).to_string(index=False))
    print(f[(f.part=='all')&(f.unit!='all')][['limit','left','right','peak','lower_clips','zero']].describe().round(2))
    return f

def response(P,mask,hard,floor,dilate):
    p,l,r,q,s,dx,dy=P
    # No change in weights after the perturbation.
    w=np.asarray(p<mask,float)
    if dilate:w*=((l<mask)&(r<mask))
    w/=np.maximum(p,0.)+floor
    a=np.maximum(l-hard,0.);b=np.maximum(r-hard,0.);c=np.maximum(p-hard,0.)
    R=.01*np.stack([.5*(l+r)-p,.5*(q+s)-p,l-p,.5*(a+b)-c,a-c],axis=2)
    X=np.stack([p,np.ones_like(p),dx,dy],axis=2)
    column=np.sqrt((w[:,:,None]*X*X).sum(1))
    Z=X/np.maximum(column[:,None,:],1.e-12)
    H=np.swapaxes(Z*w[:,:,None],1,2)
    gram=H@Z
    n=np.sum(w>0,axis=1)
    assert np.min(np.linalg.det(gram))>1.e-7 and n.min()>=32
    beta=np.linalg.solve(gram,H@R)/column[:,:,None]
    return beta[:,2,:]*58920.,n

def repeat(g,I,levels):
    sel=levels[(levels.part=='all')&(levels.unit!='all')].copy()
    sel['unit']=sel.unit.astype(int)
    sel=sel.set_index('unit')
    cutoff=g.cell.mod(100).map(sel.limit).values
    peak=g.cell.mod(100).map(sel.peak).values
    assert np.isfinite(cutoff+peak).all()
    print('Empirical numerical cutoffs and peak values',np.quantile(cutoff,[0,.5,1]),np.quantile(peak,[0,.5,1]))
    Y=I-bg_charge(g.bg.values)[:,None,None]
    records=[];maps=[]
    for choice,cap,extra in [('count',cutoff,False),('peak',peak,False),('grow',peak,True)]:
        A=np.empty((len(g),len(GRID),len(RESPONSE)))
        nobs=np.empty((len(g),len(GRID)))
        for start in range(0,len(g),640):
            pick=slice(start,start+640)
            P=prep(Y[pick])
            for j,G in enumerate(GRID):
                factor=10.**(.4*(g.g_ipd.values[pick]-G))
                m=cutoff[pick,None]/factor[:,None]
                h=cap[pick,None]/factor[:,None]
                floor=100./factor[:,None]
                a,n=response(P,m,h,floor,extra)
                if start==0 and choice=='count':
                    check=solve(P,m,floor)
                    np.testing.assert_allclose(a,check[0],atol=2.e-6)
                A[pick,j]=a
                nobs[pick,j]=n
        print('Alternative',choice,len(g),'minimum used',nobs.min(),flush=True)
        assert np.isfinite(A).all()
        np.testing.assert_allclose(A[:,:,2]-A[:,:,0],589.2,atol=1.e-6)
        _,stats,_=summarize(g,(A,nobs),choice)
        records.append(stats)
        maps.append(detector(g,A).assign(variant=choice))
    m=save('threshold_map',pd.concat(maps,ignore_index=True))
    s=save('threshold_response',pd.concat(records,ignore_index=True))
    print(s.query('field=="second"').pivot(index='model',columns='variant',values='median').round(2))
    return m

def compare(m):
    ref=load('replication_cells').query('variant=="main"').sort_values('cell')
    X=np.c_[np.ones(len(GRID)),GRID-4.,(GRID-4.)**2]
    records=[]
    for key,a in m.groupby('variant'):
        for model in RESPONSE:
            table=a.pivot(index='cell',columns='G',values=model)
            assert (ref.cell.values==table.index.values).all()
            vals=np.linalg.lstsq(X,table.to_numpy().T,rcond=None)[0][-1]
            v=ref[['cell','row','fov','observed','value']].assign(pred=vals)
            v['pred']-=v.groupby(['row','fov']).pred.transform('mean')
            for nm,col in [('training','observed'),('other','value')]:
                for f,b in [('both',v),('first',v[v.fov==1]),('second',v[v.fov==2])]:
                    x=b.pred.values
                    y=b[col].values
                    rms=np.mean(x*x)**.5
                    rho,pr=(vectorized_null(x,y,(b.row+10*b.fov).values,403) if rms>1.e-5 else (np.nan,np.nan))
                    records.append(dict(variant=key,model=model,group=nm,field=f,rms=rms,rho=rho,shuffle=pr))
    h=save('threshold_match',records)
    print(h.query('field=="both" and group=="other"').pivot(index="model",columns="variant",values="rho").round(3))
def run():
    t,v,d=read()
    q=unpack('ordered') if '--reuse' in sys.argv else extract(t,v,d)
    levels=fit(q)
    if '--fit' in sys.argv:return
    g,I=controls(t,v,d)
    m=repeat(g,I,levels)
    compare(m)
if __name__=='__main__':run()
