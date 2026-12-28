"""Local checks at the estimated saturation threshold in actual Gaia measurements."""
from scans import *
from mapping import linked
from pixels import packages,files,vec

def extract():
    t,v,d=read()
    x=linked(t,v,d)
    c=x[(x.role=='field')&(x.af>1)&(x.gateflags==0)&~x.peak&~x.blend&~x.disagree&x.G.between(4,6,inclusive='left')].copy()
    c=c[c.groupby('idx').af.transform('size')>=5].sort_values(['idx','af']).reset_index(drop=True)
    c=c[['source_id','sid','idx','af','unit','cell','fov','G','g_ipd','nu','year','mu','phase','rate','fold',
           'ipd_err','al','bg','clip','x','xLPC','zLPC','peak_e']]
    c['tid']=v.transit_id.to_numpy()[c.idx]
    ids={(a,b,int(j)):i for i,(a,b,j) in enumerate(zip(c.source_id,c.tid,c.af))}
    assert len(ids)==len(c)
    arr=np.full((len(c),216),np.nan,dtype=np.float64)
    for key,part in packages().items():
        if not key.startswith('bright_') or not set(c.source_id).intersection(part):continue
        for rec in files(key,part):
            s=rec['source_id'];tid=rec['transit_id']
            n=(vec(rec,'n_samp_al')*vec(rec,'n_samp_ac'))[1:].astype(int)
            obs=vec(rec,'af19_samples');bounds=np.r_[0,n.cumsum()]
            for af in range(2,10):
                i=ids.get((s,tid,af))
                if i is not None:arr[i]=obs[bounds[af-1]:bounds[af]]
        print(key,flush=True)
    assert np.isfinite(arr).all()
    np.testing.assert_allclose(c.peak_e,arr.max(1),atol=.001)
    lv=load('threshold_levels')
    lv=lv[lv.unit!='all'].copy();lv.unit=lv.unit.astype(int)
    for name in ['limit','peak']:
        tab=lv.pivot(index='unit',columns='part',values=name)
        c[name]=np.where(c.fold<2,c.unit.map(tab.B),c.unit.map(tab.A))
    c['set']=np.where(c.fold<2,'A','B')
    # Compute a leave-one-strip-out median without using zeros for missing CCDs.
    slots=np.full((c.idx.nunique(),8),np.nan)
    visit=pd.factorize(c.idx)[0]
    idx=c.af.values-2
    slots[visit,idx]=c.al
    ref=slots[visit];ref[np.arange(len(c)),idx]=np.nan
    c['al_other']=np.nanmedian(ref,axis=1)
    c['res']=c.al-c.al_other
    c['res_fix']=c.res-c.groupby(['sid','cell']).res.transform('median')
    c['logerr']=np.log(c.ipd_err)
    c['err']=c.logerr-c.groupby(['sid','cell']).logerr.transform('median')
    c['phase_cos']=np.cos(2*np.pi*c.phase)
    c['phase_sin']=np.sin(2*np.pi*c.phase)
    assert np.isfinite(c[['res','res_fix','limit','peak','logerr','err','bg']]).all().all()
    # All choices of rank, side and isolation use measured pixel values only.
    out=[]
    for rel in [1.,.92]:
        a=c.copy()
        dx=arr/(c.limit.values[:,None]*rel)-1.
        j=np.argmin(abs(dx),axis=1)
        u=np.arange(len(a))
        a['at']=rel
        a['distance']=dx[u,j]
        a['k']=(arr>arr[u,j,None]).sum(1)+1
        a['second']=np.partition(abs(dx),1,axis=1)[:,1]
        a['reaches']=(a['clip']>=a.k).astype(float)
        a['where']=j//12-a.x
        a['where_ac']=j%12-a.zLPC
        a['side']=np.sign(a['where'])
        a['d_al']=a.res*a.side
        a['d_al_fix']=a.res_fix*a.side
        a['dist']=abs(a['where'])
        a['other_signed']=a.al_other*a.side
        a['lim_ok']=a.peak>a.limit*1.04
        a['isolated']=a.second>.025
        a['placed']=a.dist>=.25
        a['selected']=(a.k<=7)&a.isolated&a.placed&a.lim_ok
        out.append(a)
    all_d=pd.concat(out,ignore_index=True)
    pack('edge',all_d)
    return all_d

if __name__=='__main__' and '--extract' in sys.argv:extract()

def local(a,key,bw,seed=884,draws=1500):
    a=a[abs(a.distance)<bw].copy()
    # Fit y = b0 + b1 * above + b2 * x + b3 * x * above on both sides.
    x=a.distance.to_numpy()/bw
    above=1.*(x>=0.)
    X=np.c_[np.ones(len(a)),above,x,x*above]
    w=1.-np.abs(x)
    keys=['reaches','err','logerr','d_al','d_al_fix','res','res_fix','G','nu','year','mu','rate',
          'phase_cos','phase_sin','side','dist','bg','k','other_signed']
    Y=a[keys].to_numpy()
    assert np.isfinite(Y).all()
    n=a.sid.nunique()
    stars,ids=np.unique(a.sid,return_inverse=True)
    R=np.zeros((n,4,4+len(keys)))
    np.add.at(R,ids,(w[:,None]*X)[:,:,None]*np.c_[X,Y][:,None,:])
    rand=np.random.default_rng(seed)
    cnt=np.vstack([np.ones(n),rand.multinomial(n,np.ones(n)/n,size=draws)])
    W=(cnt@R.reshape(n,-1)).reshape(len(cnt),4,-1)
    assert np.min(np.linalg.det(W[:,:,:4]))>1.e-7
    B=np.linalg.solve(W[:,:,:4],W[:,:,4:])
    raw=B[:,1,:]
    comp=B[0,0,:]
    low,high=np.quantile(raw[1:],[.025,.975],axis=0)
    info=dict(sample=key,bandwidth=bw,at=a['at'].iloc[0],stars=n,devices=a.unit.nunique(),
        n=len(a),below=sum(x<0),above=sum(x>=0),left=sum((x<0)&(x>=-.25)),right=sum((x>=0)&(x<.25)),draws=draws)
    out=[dict(**info,quantity=q,estimate=r,lo=l,hi=h,below_fit=v,above_fit=v+r) for q,r,l,h,v in zip(keys,raw[0],low,high,comp)]
    # A separate numerical solution checks the coefficient and sign.
    coef=np.linalg.lstsq(np.sqrt(w[:,None])*X,np.sqrt(w[:,None])*Y,rcond=None)[0]
    np.testing.assert_allclose(coef,B[0],atol=1.e-6)
    return out

def analyze(a):
    out=[];bins=[];counts=[]
    for value,all_data in a.groupby('at'):
        c=all_data.copy()
        for j in ['unfiltered','lim_ok','rank','isolated','placed']:
            if j=='rank':c=c[c.k<=7]
            elif j!='unfiltered':c=c[c[j]]
            counts.append(dict(at=value,step=j,windows=len(c),within=sum(abs(c.distance)<.02),devices=c.unit.nunique(),stars=c.sid.nunique()))
        assert len(c)==all_data.selected.sum()
        for h in [.02,.01,.03]:
            out+=local(c,'both',h)
        for f,g in c.groupby('fov'):out+=local(g,'field_'+str(f),.02)
        for label,g in c.groupby('set'):out+=local(g,'set_'+label,.02)
        for label,g in c.groupby(c.G>=5):
            if len(g[abs(g.distance)<.02])>=100:out+=local(g,'5-6' if label else '4-5',.02)
        for label,g in c.groupby(c.side>0):out+=local(g,'later' if label else 'earlier',.02)
        for j in range(-12,12):
            q=c[(c.distance>=j*.0025)&(c.distance<(j+1)*.0025)]
            bins.append(dict(at=value,x=(j+.5)*.0025,n=len(q),stars=q.sid.nunique(),
                **{k:q[k].mean() for k in ['reaches','err','d_al','d_al_fix','res','k','dist','side','G']}))
    save('edge_bins',bins)
    print(save('edge_counts',counts))
    u=save('edge_results',out)
    print(u.query('sample=="both" and quantity in ["reaches","err","d_al","res"]')[['at','bandwidth','n','stars','left','right','quantity','estimate','lo','hi']].round(3).to_string(index=False))
    print(u.query('sample=="both" and at==1 and bandwidth==.02 and lo*hi>0')[['quantity','estimate','lo','hi']].round(4).to_string(index=False))

if __name__=='__main__' and '--extract' not in sys.argv:
    data=unpack('edge') if '--reuse' in sys.argv else extract()
    analyze(data)
