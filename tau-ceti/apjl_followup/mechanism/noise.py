"""Expected first-order centroid shift from noisy exclusion with a correct profile."""
from scans import *
from masked import controls,prep,GRID,SCALE,bg_charge
from scipy.special import ndtr
from levels import central
from itertools import product

def bias(P,k,cut,noiseless=False):
    p0,*_,ax,az=P
    p=p0*k[:,None]
    sigma=np.sqrt(np.maximum(p,0.)+100.)
    z=(cut[:,None]-p)/sigma
    near=abs(z)<8
    n=near.sum(1)
    shift=np.zeros(len(p))
    if noiseless:return shift,n
    assert n.max()<=12
    for count in range(1,n.max()+1):
        rows=np.where(n==count)[0]
        if not len(rows):continue
        r=rows
        i,j=np.where(near[r])
        x=p[r];e=sigma[r]
        V=np.stack([x,np.ones_like(x),az[r]*k[r,None],ax[r]*k[r,None]],axis=2)/e[:,:,None]
        norms=np.linalg.norm(V,axis=1)
        D=V/norms[:,None,:]
        mask=z[r]>=8.
        zz=z[r][i,j].reshape(len(r),count)
        keep=ndtr(zz)
        toss=ndtr(-zz)
        g=-np.exp(-zz*zz/2.)/(np.sqrt(2*np.pi)*keep)
        E=D[i,j].reshape(len(r),count,4)
        # Every combination of threshold decisions on the uncertain samples.
        base=(D.transpose(0,2,1)*mask[:,None,:])@D
        total=np.zeros(len(r))
        for choice in product([0,1],repeat=count):
            state=np.asarray(choice,bool)
            joint=np.prod(np.where(state,keep,toss),axis=1)
            total+=joint
            if not state.any():continue
            A=E[:,state,:]
            G=base+A.transpose(0,2,1)@A
            U=A.transpose(0,2,1)@g[:,state,None]
            out=np.linalg.solve(G,U)[:,3,0]/norms[:,3]
            shift[r]+=out*joint
        np.testing.assert_allclose(total,1.,atol=1.e-11)
    return shift*SCALE,n

def verify():
    # Exactly one near-threshold sample: independent direct least squares
    # with an unnormalised Jacobian, on the event that the sample survives.
    I=np.arange(18)[:,None];J=np.arange(12)[None,:]
    data=np.exp(-.31*(I-8.38)**2-.57*(J-5.16)**2)*435000.
    value=data[9,6]
    target=np.array([value+.62*np.sqrt(value+100)])
    A=prep(data[None,:,:])
    p,*_,dx,dy=A
    s,n=bias(A,np.ones(1),target)
    assert n[0]==1 and abs(s[0])>.01
    X=np.c_[np.ones(160),p[0],dx[0],dy[0]]
    use=p[0]<target[0];y=np.zeros(160)
    y[8*10+5]=-np.sqrt(value+100)*np.exp(-.62**2/2)/np.sqrt(2*np.pi)
    wg=np.sqrt(p[0,use]+100)
    r=np.linalg.lstsq(X[use]/wg[:,None],y[use]/wg,rcond=None)[0]
    np.testing.assert_allclose(r[2]*SCALE,s[0],atol=1.e-6)
    flipped=bias(prep(data[None,::-1,:]),np.ones(1),target)
    np.testing.assert_allclose(s,-flipped[0],atol=1.e-7)
    symmetric=(data+data[::-1])*.5
    u=symmetric[9,6]
    even,n=bias(prep(symmetric[None,:,:]),np.ones(1),np.array([u]))
    assert n[0]>=2
    np.testing.assert_allclose(even,0.,atol=1.e-7)
    assert not bias(A,np.ones(1),target,noiseless=True)[0].any()
    print('Conditional expectation, reflection, symmetry and fixed-mask checks passed.',flush=True)

def run():
    verify()
    t,v,d=read()
    g,I=controls(t,v,d)
    I-=bg_charge(g.bg.to_numpy())[:,None,None]
    table=load('threshold_levels').query('part=="all" and unit!="all"').set_index('unit')
    cut=g.cell.mod(100).astype(str).map(table.limit).to_numpy()
    assert len(g)==27009 and np.isfinite(cut).all()
    rows=[];stars=[];curve=[]
    for label,T in [('empirical',cut),('nominal',cut*0+250000.)]:
        results=np.zeros((len(g),len(GRID)))
        close=np.zeros_like(results)
        for start in range(0,len(g),1024):
            sel=slice(start,start+1024)
            X=prep(I[sel])
            for j,m in enumerate(GRID):
                k=10.**(.4*(g.g_ipd.to_numpy()[sel]-m))
                results[sel,j],close[sel,j]=bias(X,k,T[sel])
        summary=[]
        for (sid,f),c in g.groupby(['sid','fov']):
            if len(c)<5 or c.idx.nunique()<3:continue
            L=results[c.index,:].mean(0)
            summary.append(dict(sid=sid,source_id=t.source_id[sid],fov=f,n=len(c),**{'g'+str(y):r for y,r in zip(GRID,L)}))
        obs=pd.DataFrame(summary)
        obs=obs[obs.groupby('sid').fov.transform('size')==2]
        stars.append(obs.assign(model=label))
        a,b=[obs[obs.fov==f].sort_values('sid').set_index('sid') for f in (1,2)]
        assert a.index.equals(b.index)
        cols=['g'+str(y) for y in GRID]
        v1=a[cols].values;v2=b[cols].values
        X=np.c_[np.ones(len(GRID)),GRID-4.,(GRID-4.)**2]
        for field,V in [('first',v1),('second',v2),('common',.5*(v1+v2)),('delta',v2-v1)]:
            for j,m in enumerate(GRID):
                take=(g.fov.to_numpy()==(1 if field=='first' else 2)) if field in ['first','second'] else np.ones(len(g),bool)
                u=results[take,j]
                rows.append(dict(model=label,field=field,trial=m,windows=len(u),near=sum(close[take,j]>0),maximum=close[take,j].max(),
                    mean_abs=abs(u).mean(),q99=np.quantile(abs(u),.99),pooled=u.mean(),**central(V[:,j])))
            slope=np.linalg.lstsq(X,V.T,rcond=None)[0][-1]
            curve.append(dict(model=label,field=field,**central(slope)))
        print('Finished',label,flush=True)
    save('noise_stars',pd.concat(stars,ignore_index=True))
    z=save('noise_summary',rows)
    print(z.query('trial==3.3').round(4).to_string(index=False))
    print(save('noise_curve',curve).round(4).to_string(index=False))
if __name__=='__main__':run()
