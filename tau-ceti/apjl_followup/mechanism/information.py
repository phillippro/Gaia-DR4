"""Flux-dependent sensitivity of a masked position fit, using only controls.

The number is the ratio of the *local* position standard errors with and
without the estimated mask, given identical flux, gradients and weights.
It does not supply a signed astrometric correction.
"""
from scans import *
from masked import prep, controls, bg_charge
from levels import central
TRIALS=np.round(np.arange(1.5,7.01,.1),1)

def response(I,mag,lim,check=False):
    p,_,_,_,_,dx,dy=prep(I)
    X=np.stack([p,np.ones_like(p),dy,dx],axis=2)
    X/=np.sqrt((X*X).sum(1))[:,None,:]
    Xt=np.swapaxes(X,1,2)
    gain=np.empty((len(X),len(TRIALS)))
    lost=np.empty((len(X),len(TRIALS)),int)
    for i,k in enumerate(TRIALS):
        scale=10.**(.4*(mag-k))
        w=1./(np.maximum(p,0.)+100./scale[:,None])
        peak=p>=(lim/scale)[:,None]
        th=Xt*w[:,None,:]
        full=th@X
        masked=(th*(~peak)[:,None,:])@X
        # The bottom right element of the inverse information matrix
        # accounts for the other three nuisance parameters being free.
        a=np.linalg.inv(full)[:,3,3]
        b=np.linalg.inv(masked)[:,3,3]
        assert (a>0).all() and (b>0).all()
        gain[:,i]=np.sqrt(b/a)
        lost[:,i]=peak.sum(1)
        if check and i%6==0:
            for j in range(4):
                # Independent check by weighted projection of the AL
                # derivative off the other columns.
                info=[]
                for use in (np.ones(p.shape[1],bool),~peak[j]):
                    V=X[j,use]*np.sqrt(w[j,use,None])
                    e=V[:,3]-V[:,:3]@np.linalg.lstsq(V[:,:3],V[:,3],rcond=None)[0]
                    info.append(e@e)
                np.testing.assert_allclose(gain[j,i],np.sqrt(info[0]/info[1]),atol=1.e-9)
    assert gain.min()>1.-1.e-8
    assert np.isfinite(gain).all()
    np.testing.assert_allclose(gain[lost==0],1.,atol=1.e-9)
    return gain,lost

def run():
    t,v,d=read()
    g,I=controls(t,v,d)
    assert len(g)==27009 and g.sid.nunique()==64
    I-=bg_charge(g.bg.values)[:,None,None]
    lev=load('threshold_levels').query('part=="all" and unit!="all"')
    cut=g.cell.mod(100).astype(str).map(lev.set_index('unit').limit).to_numpy()
    assert np.isfinite(cut).all()
    packed=[];counts=[]
    for j in range(0,len(g),680):
        ind=slice(j,j+680)
        A,N=response(I[ind],g.g_ipd.to_numpy()[ind],cut[ind],j==0)
        packed.append(A);counts.append(N)
        if j%6800==0:print('AL information windows through',j+len(A),flush=True)
    V=np.vstack(packed);N=np.vstack(counts)
    rows=[];info=[]
    for (sid,f),h in g.groupby(['sid','fov']):
        # All 27,009 windows are used. Set aside a field with zero measurements.
        if len(h)==0:continue
        gain,loss=[np.median(b[h.index],axis=0) for b in [V,N]]
        for k,x,l in zip(TRIALS,gain,loss):
            rows.append(dict(sid=sid,source_id=t.source_id[sid],fov=f,g=k,windows=len(h),
                             visits=h.idx.nunique(),amplification=x,masked=l))
    s=save('information_controls',rows)
    for k,u in s.groupby('g'):
        row=dict(g=k,windows=len(V),fewest_left=160-N[:,list(TRIALS).index(k)].max())
        for f in (1,2):
            v=u[u.fov==f]
            q=central(v.amplification)
            for attr,y in q.items():row[attr+str(f)]=y
            row['lost'+str(f)]=v.masked.median()
        row['amplification']=(row['median1']+row['median2'])/2.
        info.append(row)
    r=save('information_curve',info)
    print(r[r.g.isin([2.,2.8,3.3,3.8,4.,4.5,5.,5.5,6.])].round(3).to_string(index=False))
if __name__=='__main__':run()
