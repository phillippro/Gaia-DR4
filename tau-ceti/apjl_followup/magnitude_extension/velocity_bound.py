"""Minimum RMS at any phase for a circular orbit, with a period interpolation guard."""
import numpy as np
import pandas as pd
from select_sample import read, save, BASE, ROOT, digest

def values(p,dt,U,kp):
    """The two Gram eigenvalues include arbitrary independent velocity constants."""
    phase=(2*np.pi/p[:,None])*dt[None,:]
    c,s=np.cos(phase),np.sin(phase)
    x,y=c-(c@U)@U.T,s-(s@U)@U.T
    a,b,d=np.sum(x*x,axis=1),np.sum(x*y,axis=1),np.sum(y*y,axis=1)
    half=np.hypot((a-d)*.5,b)
    gain=kp/(p*np.sqrt(len(dt)))
    return gain*np.sqrt((a+d)*.5-half),gain*np.sqrt((a+d)*.5+half)

def main():
    h,f=(ROOT/'Coverage.sha256').read_text().split()
    assert digest(ROOT/f)==h
    nights=read(BASE/'out/espresso_nights.tsv')
    tau=read(BASE/'out/orbits.tsv').query("label=='Tau Ceti'").iloc[0]
    assert tau.P==385.2 and tau.dP==5.8 and tau.e==0
    kp=2.*np.pi*149597870700./86400.*tau.alpha/tau.plx*np.sin(np.deg2rad(tau.inc))
    np.testing.assert_allclose(kp/tau.P,tau.K,rtol=1.e-11)
    rows=[];curves=[]
    for model in ['one','season']:
        for product in ['standard','telluric']:
            q=nights[(nights['sample']=='guard')&(nights['product']==product)&(nights.era=='ESPRESSO19')].sort_values('t')
            assert len(q)==113 and q.night.nunique()==113 and q.season.nunique()==5
            dt=q.t.values-q.t.mean()
            y=q.rv.to_numpy()
            B=(np.ones((len(q),1)) if model=='one' else pd.get_dummies(q.season).to_numpy(float))
            U=np.linalg.qr(B)[0]
            rms=lambda x:np.sqrt(np.mean(x**2))
            yy=y-B@np.linalg.lstsq(B,y,rcond=None)[0]
            observed=rms(yy)
            for band,l,r in [('fixed',tau.P,tau.P),('two_errors',tau.P-2*tau.dP,tau.P+2*tau.dP),
                             ('window',310.,410.)]:
                n=int(round((r-l)/.002))
                p=np.linspace(l,r,n+1)
                step=(r-l)/n if n else 0.
                chunks=[values(p[i:i+1024],dt,U,kp) for i in range(0,len(p),1024)]
                small,big=[np.concatenate(g) for g in zip(*chunks)]
                j=np.argmin(small)
                period=p[j]
                # Operator norm of an orthogonal projection is 1. Each phase's
                # normalized norm is Lipschitz with this bound. Taking a minimum
                # preserves a common Lipschitz constant.
                lip=(kp/l)*(1./l+2.*np.pi*rms(dt)/l**2)
                guard=.5*step*lip
                limit=small[j]-guard
                t=2.*np.pi*dt/period
                A=np.c_[np.cos(t),np.sin(t)]
                M=A-B@np.linalg.lstsq(B,A,rcond=None)[0]
                _,s,VT=np.linalg.svd(M,full_matrices=False)
                phase=np.arctan2(VT[-1,1],VT[-1,0])
                v=kp/period*np.cos(t-phase)
                vr=v-B@np.linalg.lstsq(B,v,rcond=None)[0]
                np.testing.assert_allclose([small[j],big[j],rms(vr)],
                    s[[1,0,1]]*kp/(np.sqrt(len(q))*period),rtol=1.e-10)
                lower=max(0.,limit-observed)
                assert min(rms(yy-vr),rms(yy+vr))>=lower-1.e-8
                rows.append(dict(product=product,model=model,period_range=band,n=len(q),columns=B.shape[1],
                    left=l,right=r,k_times_period=kp,observed=observed,grid_min=small[j],at_period=period,
                    step=step,lipschitz=lip,guard=guard,lower=limit,residual_lower=lower,
                    phase_rad=phase,time_origin=q.t.mean(),tests=len(p)))
                if product=='standard' and band=='window':
                    curves.append(pd.DataFrame(dict(model=model,period=p[::25],low=small[::25],high=big[::25],
                        observed=observed)))
    z=pd.DataFrame(rows)
    save('velocity_bound',z)
    save('velocity_curve',pd.concat(curves,ignore_index=True))
    print(z[['product','model','period_range','observed','grid_min','at_period','guard','lower','residual_lower']].round(5).to_string(index=False))

if __name__=='__main__':main()
