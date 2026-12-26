"""How often does the fixed 590 µas envelope survive calibration resampling?

These are conditional sensitivity counts, not probabilities of a planet.
"""
from envelope import *
import sys,os

def response_draws():
    # Reuse the frozen 10,000 pairs of whole-training-star resamples.
    parent=Path(os.environ.get('TAU_STUDY',R.parent/'independent_validation')).resolve()
    sys.path.insert(0,str(parent))
    import study as main
    s=main.tau_star()
    d,c=get()
    Op=operator(d,'base')
    E=s.held()
    draws=[]
    for m,tag in enumerate(TAGS):
        B=main.coefs(m,'visits')
        assert B.shape[0]==10001
        r=main.errors(E,s,B,m)
        check(d[tag+'_held'].values,r[0])
        check(r,r[0]-s.corr(B-B[0])@Op.T,3.e-7)
        draws.append(r)
    return draws

def bracket(g,rr,alpha=590.,k=5.,steps=64):
    """Vectorized enclosure of min_c (RMS^2(orbit)-RMS^2(null)) for each draw."""
    p=g.grid
    r=rr/np.sqrt(g.N)
    r0=np.linalg.norm(r,axis=1)
    H=hcap(p,alpha,k)
    Hlo=hcap(np.minimum(p+g.step,p[-1]),alpha,k)
    pads=g.period_allowance(r0,alpha)
    theta=2*np.pi*np.arange(steps)/steps
    v=np.stack([np.cos(theta),np.sin(theta)])
    lo=np.full(len(r),np.inf)
    hi=lo.copy()
    for s in (-1,1):
        D,F=g.D[s],g.D[-s]
        C,U=g.mats[s]
        diff=np.hypot(C[:,0,0]-C[:,1,1],2*C[:,0,1])
        cross=np.linalg.norm(U,ord=2,axis=(1,2))
        ds=np.linalg.norm(D,ord=2,axis=(1,2))
        fs=np.linalg.norm(F,ord=2,axis=(1,2))
        # Feasible upper score uses h=H and w aligned with F^T z, or the
        # face-on case. Bound the positive square by H^2 (||D||+||F||)^2.
        loss=(H*(ds+fs))**2
        m=np.sum(v*(C@v),axis=1)
        Uv=alpha*(U@v)
        rows=max(8,min(256,600000//(len(p)*steps)))
        for start in range(0,len(r),rows):
            sl=slice(start,start+rows)
            u=r[sl]
            # Shapes are [draw, period, angle] or [draw, period, coordinate].
            b=(u@D.transpose(0,1,2)).transpose(1,0,2)
            a=(u@F).transpose(1,0,2)
            lin=b@v
            q0=alpha*(alpha*m-2*lin)
            length=np.sqrt((a[:,:,0,None]-Uv[:,0])**2+(a[:,:,1,None]-Uv[:,1])**2)
            slope=2*(lin-alpha*m-length)
            phipad=(alpha**2*diff+alpha*(np.linalg.norm(b,axis=2)+Hlo*cross))*(np.pi/steps)**2
            low=(q0+Hlo[:,None]*np.minimum(slope,0.)).min(axis=2)-phipad
            upper=(q0+np.minimum(H[:,None]*slope+loss[:,None],0.)).min(axis=2)
            lo[sl]=np.minimum(lo[sl],low.min(1)-pads[sl])
            hi[sl]=np.minimum(hi[sl],upper.min(1))
    assert np.isfinite(lo+hi).all() and np.all(hi>=lo-1.e-7)
    return lo,hi
def main():
    d,c=get()
    geos=[(Geometry(d,'base',GRID[::4]),64),(Geometry(d,'base'),192),
          (Geometry(d,'base',np.linspace(GRID.min(),GRID.max(),465)),512)]
    out=[];res=[]
    for tag,B in zip(TAGS,response_draws()):
        r0=np.sqrt(np.mean(B*B,axis=1))
        ix=np.arange(len(B))
        lo=np.full(len(B),-np.inf);hi=-lo
        stage=np.zeros(len(B),dtype=int)
        for j,(g,num) in enumerate(geos):
            if not len(ix):break
            lower,upper=bracket(g,B[ix],steps=num)
            stage[ix]=j
            lo[ix]=np.maximum(lo[ix],lower)
            hi[ix]=np.minimum(hi[ix],upper)
            assert np.all(lo<=hi+1.e-7)
            ix=np.flatnonzero((lo<=0)&(hi>=0))
            print(tag,'angular steps',num,'unresolved',len(ix),flush=True)
        status=np.where(lo>0,'worse',np.where(hi<0,'can_improve','unresolved'))
        lowr=np.sqrt(np.maximum(0.,lo+r0**2))-r0
        highr=np.sqrt(np.maximum(0.,hi+r0**2))-r0
        base=read('bounds').query('tag==@tag and alpha==590 and half_width==11.6 and K_limit==5').iloc[0]
        assert lowr[0]<=base.upper_excess and highr[0]>=base.lower_excess
        res.append(pd.DataFrame(dict(tag=tag,draw=np.arange(len(B)),stage=stage,
                    no_orbit=r0,lower_excess=lowr,upper_excess=highr,status=status)))
        sub=status[1:]
        out.append(dict(tag=tag,n=len(sub),worse=sum(sub=='worse'),can_improve=sum(sub=='can_improve'),
                        unresolved=sum(sub=='unresolved'),min_low=lowr[1:].min(),median_low=np.median(lowr[1:]),
                        median_high=np.median(highr[1:]),max_high=highr[1:].max()))
    save('calibration_draws',pd.concat(res,ignore_index=True))
    save('calibration_summary',out)
    print(pd.DataFrame(out).round(3).to_string(index=False))
if __name__=='__main__':main()

