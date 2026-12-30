"""Clock shapes for a field-star falsification test, in BJD TCB.

For an RV-defined waveform use the same velocity-only mode for every
nearby star. Select the clock before fitting any reference astrometry.
"""
from rvlong import *
EPOCH=2455197.5+7.5*Y
def clock(k,label,kind,p,e,t0,scale,extra=0):
    return dict(field=k,clock=label,source=kind,P=p,e=e,T=t0,width=scale,condition=extra)
def rvclk(k,label,kind,p,e,t0,scale,extra=0):
    return clock(k,label,kind,p/(1.-LB),e,EPOCH+(t0-tdb(EPOCH))/(1.-LB),scale,extra)
def main():
    out=[]
    for k,case,scale in [('w07','base',10.),('w13','base',1.5),('w14','check',.35)]:
        d=dataset(k,case);g=Orb(d)
        with np.load(STORE/'orbit'/f'{k}_{case}_0.npz')as a:
            p,e,t0,w,K=g.decode(a['z0'][None,:])[0]
        ref=rd(OUT/'orbit'/f'{k}_{case}_0.csv')[0]
        assert abs(p-float(ref['peakP']))<1.e-6
        out.append(rvclk(k,'main','stellar_velocities',p,e,t0,scale))
    out.append(rvclk('w21','main','stellar_velocities',331.526,.9462,2459962.586,.35))
    r=next(a for a in rd(P/'input/nss.csv')if a['key']=='w03')
    out.append(clock('w03','main','catalogue_conditioned',float(r['period']),float(r['eccentricity']),EPOCH+float(r['t_periastron']),.35))
    out.append(rvclk('w25','main','velocity_peak',46.392,0.,2458000.,.35))
    out.append(clock('h206','main','illustrative_4yr',4.*Y,0.,EPOCH,.35,2))
    # Conditional tests following removal of the appropriate long signal.
    out.append(rvclk('w14','transit','photometry',2.347718,0.,2458000.,.035,1))
    out.append(rvclk('w13','secondary','residual_peak',177.7,0.,2458000.,.35,1))
    for r in out:print(r,flush=True)
    path=P/'near';path.mkdir(exist_ok=True);save(path/'clocks.csv',out)
if __name__=='__main__':main()
