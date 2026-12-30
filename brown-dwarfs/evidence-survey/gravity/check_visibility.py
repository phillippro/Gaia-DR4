"""Regression on the measured wavelength, uv, variance and phase references.
Include an unmodelled polynomial leakage amplitude up to 40 times the signal.
Use two independent on-axis raw exposures as the input for the test.
"""
from astrometric import *
def trial(flag):
    rng=np.random.default_rng(519947+flag)
    a=getdata('206',0)
    b=getdata('206',5)
    ref=mean_ref(b)
    assert np.mean(a['valid'])>.4
    position=np.array([-80.379,175.989])
    v=abs(ref);phi=np.angle(ref)
    a.update(amplitude=v,refarg=phi,block=0)
    # Bypass all sky likelihoods. Insert an exactly known point-source
    # plus arbitrary complex polynomial leakage in the measured frame.
    w=a['w'];t=(w-w.mean())/np.ptp(w)*2.
    phase=-(TAU*MAS)*(a['u']*position[0]+a['v']*position[1])[:,None]/w
    X=np.polynomial.legendre.legvander(t,4)
    c=(rng.normal(size=(len(phase),5))+1j*rng.normal(size=(len(phase),5)))*.025
    if flag==1:c*=4.
    a['z']=np.tile(ref,(len(c)//6,1))*(.003*np.exp(1j*phase)+c@X.T)
    a['valid']&=rng.random(a['z'].shape)>.06
    a['error']=a['error'].real+1.75j*a['error'].imag
    records=rows([a]);assert len(records)>=15
    s=Surface(records,[-79.7,174.1],radius=10.,ds=.20)
    exact=records[4].direct(position);den=records[4].dense(position)
    err=float(np.max(abs(den-exact)/np.maximum(1.,abs(den))))
    aerr,rerr=s.check()
    axis,z=s.grid(.32)
    peaks=s.top(axis,z['all'])
    loc=location(peaks[0])
    off=norm(loc-position)
    at=s.terms(position);amp=at[:,0].sum()/at[:,1].sum()
    report=dict(trial=flag,n=len(records),dense=err,interp=aerr,interp_rel=rerr,fit_gain=peaks[0]['gain'],east=loc[0],north=loc[1],
                offset=off,amplitude=amp,injected=.003)
    print(report,flush=True)
    assert err<5.e-8 and off<.00025 and abs(amp-.003)<1.e-8
    return report
if __name__=='__main__':save('input_check',[trial(0),trial(1)])

