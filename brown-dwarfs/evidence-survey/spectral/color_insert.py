"""Injection through pixel extraction including re-registration of line labels."""
import sys
import numpy as np
import line_colors as co
import clock_inject as ci
import clock_fit as cl
from spline_fit import operator,solve
from profile_segments import directions,profile_block,bg
OUT=co.OUT/'changes'
TESTS=dict(velocity=(0,.001*cl.amps[0]),thermal=(1,.100),strength=(2,.100),
           wavelength=(3,.100),intensity=(4,.5),odd=(6,.65))
def perturb(g,origin,model,labels,which,sign):
    t,H=ci.timebank()
    ix,se,dat=g;j=dat[:,0].astype(int);u=dat[:,1]+model['shiftgrid']-model['v'][j]
    with np.load(cl.H/'fit_standard.npz') as f:m=H[:,0]-H[f['T'],0].mean()
    ft=m[ix[j]];b=dat.copy()
    if which=='base':return (ix,se,b),0.
    idx,amp=TESTS[which];q=sign*amp*ft
    L=labels(u+origin-model['shiftgrid'])
    if idx<=3:
        if idx:q=q*L[:,idx-1]
        def flux(z):
            i,a,_=operator(z,model['step'],len(model['spectrum']))
            return model['amp'][j]*np.einsum('ij,ij->i',a,model['spectrum'][i])
        d=flux(u-q)-flux(u)
    elif idx==4:d=model['amp'][j]*L[:,3]*q
    else:
        assert idx==6
        d=directions(model,u,j)[:,6]*q
    b[:,2]+=d
    if which=='velocity':
        oracle=ci.alter(g,(None,model),ci.wave('pV' if sign>0 else 'nV'))
        np.testing.assert_allclose(b,oracle[-1],rtol=1.e-9,atol=2.e-11)
    return (ix,se,b),abs(q).max()
def run(h,which,trial):
    OUT.mkdir(exist_ok=True,parents=True)
    g,origin,meta,y,u=co.raw(h);v,corr=co.register(y,origin)
    alt=solve(g,1.45,.013,True)
    labels,_=co.make_labels(u,v,'base')
    rows=[]
    for name in which:
        for sign in ([0]if name=='base'else[1,-1]):
            key={1:'p',-1:'n',0:''}[sign]+name
            q,m=perturb(g,origin,alt[1],labels,name,sign)
            met,z=solve(q,iterations=54,training='profiles')
            assert met['max_dv']<.00015 and met['max_sd']<2.3
            reg,c=co.register(z,origin)
            fn,_=co.classes(origin,reg,origin+z['Xstar']-z['shiftgrid'],'base')
            val,r=profile_block(h,q,met,z,False,alt,basis=fn,keys=co.KEYS)
            if name=='base':
                with np.load(co.OUT/f'base_{h:02d}.npz')as ref:
                    for k in ('info','rhs','v'):np.testing.assert_allclose(val[k],ref[k],rtol=1.e-7,atol=1.e-7)
            if not trial:np.savez_compressed(OUT/f'{key}_{h:02d}.npz',**val)
            change=q[-1][:,2]-g[-1][:,2]
            r.update(test=key,max_mod=m,flux_rms=np.std(change),register=reg,reg_change=reg-v,
                     correlation=c,change=c-corr,max_dv=met['max_dv'],max_sd=met['max_sd'])
            print(h,key,met['max_dv'],round(reg-v,5),r['flux_rms'],flush=True)
            rows.append(r)
    bg.save(OUT/(('trial_'if trial else 'record_')+which[0]+'_%02d.csv'%h),rows)
if __name__=='__main__':
    k=int(sys.argv[1]);h=co.eligible()[k%15]
    cases=[['base','velocity','odd'],['thermal','strength'],['wavelength','intensity']]
    if 'test' in sys.argv:run(h,['base']+list(TESTS),True)
    else:run(h,cases[k//15],False)

