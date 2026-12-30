"""Photometric colors, an extinction-only test, and matched luminosity scales."""
from measure import *
from itertools import product

PIV=np.array([filt(b)[3] for b in 'gri'])
def interpolate(n,band,tt,mode='linear'):
    v,W,l,r=interp(n,band,tt)
    f=v.f.to_numpy()
    if mode=='log': f=np.exp(W@np.log(f))
    elif mode=='linear': f=W@f
    else:raise ValueError(mode)
    return f,np.linalg.norm(W*v.e.to_numpy(),axis=1),l,r,W,v

def colors():
    rows=[];diagnostics=[];curve=[]
    for n,(t0,z,D,ebv,_) in SN.items():
        w=read('clock').query("name==@n and source=='forced' and band=='W1'").iloc[0]
        for tag,t in [('fixed',[245.,430.,610.]),('rise',[w.a,w.b])]:
            store={}
            for band in ('G','g','r','i'):
                f,e,a,b,W,v=interpolate(n,band,t)
                log=np.exp(W@np.log(v.f.to_numpy()))
                scale=rate_to_mJy() if band=='G' else 1.
                for j,x in enumerate(t):
                    rows.append(dict(name=n,interval=tag,band=band,t=x,left=a[j],right=b[j],span=b[j]-a[j],
                                     f_mJy=f[j]*scale,s_mJy=e[j]*scale,log_mJy=log[j]*scale))
                cov=(W*v.e.to_numpy()**2)@W.T
                store[band]=f,log,cov,v,W
            for i,j in ([(0,1),(1,2),(0,2)] if len(t)==3 else [(0,1)]):
                spec=dict(name=n,interval=tag,a=t[i],b=t[j])
                for band in 'gri':
                    f,log,cov,v,W=store[band]
                    spec['d'+band]=-np.log(f[j]/f[i])/SCALE
                    d=W[j]/f[j]-W[i]/f[i]
                    spec['e'+band]=np.linalg.norm(d*v.e)/SCALE
                    spec['log_d'+band]=-np.log(log[j]/log[i])/SCALE
                    for slope,power in [(0.6,'wind'),(1.5,'snow')]:
                        # Same weighting as fluxes, avoid raising a negative pre-event age to a power.
                        p=W@np.maximum(v.t.to_numpy(),1.)**(-slope)
                        assert v.t.to_numpy()[np.any(W!=0,axis=0)].min()>0.
                        spec[power+'_'+band]=-np.log(p[j]/p[i])/SCALE
                spec['dgi']=spec['dg']-spec['di']
                spec['dgi_log']=spec['log_dg']-spec['log_di']
                spec['e_gi']=np.hypot(spec['eg'],spec['ei'])
                # Fixed color + additional screen with the visual dimming set by g alone.
                for rv in [2.0,3.1,5.0]:
                    kg,kr,ki=extinction(PIV/(1+z),rv)
                    for p in ('wind','snow'):
                        ag=spec['dg']-spec[p+'_g']
                        ai=spec['di']-spec[p+'_i']
                        pred=spec['dg']-spec[p+'_i']-ag*ki/kg
                        diagnostics.append(dict(**spec,RV=rv,law=p,Ag=ag,Ai=ai,
                            pred_dgi=pred,delta=spec['dgi']-pred,se_delta=np.hypot(spec['eg']*ki/kg,spec['ei']),
                            no_screen_dgi=spec[p+'_g']-spec[p+'_i'],excess=ag/kg,
                            ratio=ai/ag if ag>0 else np.nan,screen_ratio=ki/kg))
        # Near-simultaneous ground colors. Each g visit has a unique mutual nearest i within 1 d.
        g=visits(n,'g');d=visits(n,'i')
        for k,r in g.iterrows():
            j=(d.t-r.t).abs().idxmin();s=d.loc[j]
            if abs(s.t-r.t)>1. or (g.t-s.t).abs().idxmin()!=k:continue
            curve.append(dict(name=n,t=(r.t+s.t)/2,dt=s.t-r.t,color=-np.log(r.f/s.f)/SCALE,
                       error=np.hypot(r.e/r.f,s.e/s.f)/SCALE))
    save(rows,'interpolation');save(curve,'gi_epochs')
    z=save(diagnostics,'screen')
    print(z[(z.RV==3.1)&(z.law=='wind')][['name','a','b','dg','di','dgi','e_gi','dgi_log','pred_dgi','ratio']].round(3).to_string(index=False))

def nuL(b,f,D):
    return sphere(D)*1.e-26*(c*1e10/filt(b)[3])*np.asarray(f)
def gri(f,D,ebv):
    nus=c*1e10/PIV
    # Use the observed central wavelengths as a descriptive window, not a k correction.
    scale=10**(.4*extinction(PIV)*ebv)
    return -np.trapezoid(np.asarray(f)*scale,nus,axis=-1)*1.e-26*sphere(D)
def scale_test():
    opt=result('interpolation');z=read('ir_dates')
    answers=[]
    for n,(_,_,D,ebv,_) in SN.items():
        m=read('clock').query("name==@n and source=='forced' and band=='W1'").iloc[0]
        a,b=m.a,m.b
        x=opt[(opt.name==n)&(opt.interval=='rise')].pivot(index='t',columns='band',values='f_mJy')
        ga,gb=x.G.to_numpy()
        _,err,_,_,W,v=interpolate(n,'G',[a,b])
        p=W@v.t.to_numpy()**(-.6)
        optical=nuL('G',ga-gb,D)
        deficit=nuL('G',ga*p[1]/p[0]-gb,D)
        # All four extrema respect the bracket assumption, without a Gaussian timing prior.
        vals=[nuL('G',f1-f2,D) for f1,f2 in product(*[v.f.to_numpy()[w>0]*rate_to_mJy() for w in W])]
        o=nuL('G',np.linalg.norm(err)*rate_to_mJy(),D)
        filters=['g','r','i']
        flux=x[filters].to_numpy()
        for use in ('published','aperture'):
            pairs=[]
            for band in ('W1','W2'):
                t=z[(z.name==n)&(z.band==band)&z.matched].copy()
                ref=t if n==DA else t[t.phase<800]
                f=np.median(ref.ratio)
                ids=[(t.phase-q).abs().idxmin() for q in (a,b)]
                y=t.loc[ids]
                assert abs(y.phase.to_numpy()-[a,b]).max()<.2
                pairs.append(y.flux.to_numpy() if use=='published' else y.aper.to_numpy()*f)
            u,v2=pairs
            w1=nuL('W1',u[1]-u[0],D);w2=nuL('W2',v2[1]-v2[0],D)
            a1,a2=[filt(q)[3] for q in ('W1','W2')]
            interval=.5*(u[1]-u[0]+v2[1]-v2[0])*c*1e10*(1/a1-1/a2)*1e-26*sphere(D)
            for ext in ([0.,.68,.98,1.28] if n==DA else [0.,ebv]):
                f=gri(flux,D,ext)
                answers.append(dict(name=n,source=use,a=a,b=b,D=D,ebv_gri=ext,G_drop=optical,G_err=o,
                              G_bracket_min=min(vals),G_bracket_max=max(vals),G_wind_ratio=p[1]/p[0],
                              G_wind_deficit=deficit,gri_loss=f[0]-f[1],W1_gain=w1,W2_gain=w2,
                              IR_interval_gain=interval,W1_per_G=w1/optical,W1_per_deficit=w1/deficit,
                              window_ratio=interval/(f[0]-f[1])))
    t=save(answers,'luminosity_scales')
    print(t[t.source=='published'][['name','ebv_gri','G_drop','G_wind_deficit','gri_loss','W1_gain','W2_gain','IR_interval_gain','window_ratio']].to_string(index=False,float_format=lambda f:f'{f:.3g}'))

if __name__=='__main__':colors();scale_test()
