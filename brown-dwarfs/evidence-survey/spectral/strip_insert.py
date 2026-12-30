"""CD-35 B. Put a velocity or an antisymmetric brightness pattern
in the observed pixels. Use the empirical line-colour measurement for
recovery, without supplying the generating surface or the orbital phase.
"""
import strip_map as sm
import clock_inject as ci
import clock_fit as cl
import line_colors as co
import color_motion as cm
from spline_fit import move,solve
from profile_segments import profile_block,eligible,bg
import numpy as np
import sys
BASE=sm.OUT/'insert'
N=15
K=cl.amps[0]*.001
M=sm.operators(np.array([0.]),9.58,.60)[2]
# 0.2993 is the representative *band* contrast, not a bolometric ratio.
A=K/M.sum()
TEMP=.29926641721131625
def cases():
    # gray brightness, heat exchange, translation, local spectrum
    z=np.zeros(4);o=np.ones(4)
    yield 'base',z,z,0.,'emp'
    yield 'move',z,z,K,'emp'
    yield 'gray',o*A,z,0.,'emp'
    yield 'thermal',z,o*A/TEMP,0.,'emp'
    for a,s in [('gray',1),('thermal',2)]:
        for j in range(4):
            b=np.eye(4)[j]
            yield a+str(j),b*A if s==1 else z,b*A/TEMP if s==2 else z,0.,'emp'
    for lab in ['external','hard','soft','vs8','vs11','limb0','limb9']:
        for a,s in [('gray',1),('thermal',2)]:
            yield lab+'_'+a,o*A if s==1 else z,o*A/TEMP if s==2 else z,0.,lab
    # Tests for linear superposition and contrast rescaling.
    for lab in ['gray','thermal']:
        a,b=(o*A,z)if lab=='gray'else(z,o*A/TEMP)
        yield lab+'_mixed',a,b,-K,'emp'
        yield lab+'_half',.5*a,.5*b,0.,'emp'
        yield lab+'_two',2.*a,2.*b,0.,'emp'
def perturb(g,origin,alt,v,name,a,b,k,source,sg):
    y=alt[1];j=g[2][:,0].astype(int)
    w=ci.wave('pV')[:,0]/(K*1.e3)
    p=sg*w[g[0][j]];m=move(g,y,w*sg*k);dat=m[2]
    x=dat[:,1]+y['shiftgrid']-y['v'][j]-k*p
    log={}
    P=sm.design(y,x,j,origin,sm.RUNS[source]+(v,),log,.33)
    r=p*(P[:,3:]@np.r_[a,b]);dat[:,2]+=r
    corr=np.array([log['mom'+str(i)]for i in range(4)])
    meta=dict(shift=sg*k*1.e3,gray=sg*(corr@a)*1.e3,thermal=sg*log['contrast']*(corr@b)*1.e3,
        max_gray=np.max(abs(p))*max(abs(a)),max_thermal=np.max(abs(p))*max(abs(b)),
        moment=log['moment'],contrast=log['contrast'],source=source,transfer=log['transfer'])
    assert max(meta['max_gray'],meta['max_thermal'])<1.
    if name=='move':
        expected=ci.alter(g,alt,ci.wave(('p'if sg>0 else'n')+'V'))
        np.testing.assert_allclose(dat,expected[-1],atol=2.e-10,rtol=1.e-9)
    return m,meta
def run(h,labels,test=False,experiments=None,folder=BASE):
    if experiments is None:experiments=cases()
    folder.mkdir(exist_ok=True,parents=True)
    g,origin,meta,y,u=co.raw(h)
    v,corr=co.register(y,origin)
    alt=solve(g,1.45,.013,True,training='profiles')
    vv,cc=co.register(alt[1],origin)
    rows=[]
    for name,a,b,k,source in experiments:
        if name not in labels:continue
        for sig in ([0]if name=='base'else[1,-1]):
            key={1:'p',-1:'n',0:''}[sig]+name
            m,d=perturb(g,origin,alt,vv,name,a,b,k,source,sig)
            met,z=solve(m,iterations=54,training='profiles')
            assert met['max_dv']<.00015 and met['max_sd']<2.3
            reg,c=co.register(z,origin)
            fn,_=co.classes(origin,reg,origin+z['Xstar']-z['shiftgrid'],'base')
            val,r=profile_block(h,m,met,z,False,alt,basis=fn,keys=co.KEYS)
            if name in ['base','move']:
                path=co.OUT/f'base_{h:02d}.npz' if name=='base'else co.OUT/'changes'/f'{key[0]}velocity_{h:02d}.npz'
                with np.load(path)as ref:
                    for item in ('info','rhs','v'):np.testing.assert_allclose(val[item],ref[item],rtol=1.e-7,atol=1.e-7)
            if not test:np.savez_compressed(folder/f'{key}_{h:02d}.npz',**val)
            change=m[-1][:,2]-g[-1][:,2]
            r.update(tag=key,name=name,sign=sig,flux_rms=np.std(change),registration=reg,reg_change=reg-v,
                 correlation=c,change=c-corr,max_dv=met['max_dv'],max_sd=met['max_sd'],**d)
            print(h,key,met['max_dv'],round(reg-v,5),r['flux_rms'],r['max_thermal'],flush=True)
            rows.append(r)
    bg.save(folder/(('test_'if test else 'input_')+labels[0]+'_%02d.csv'%h),rows)
if __name__=='__main__':
    i=int(sys.argv[1]);h=eligible()[i%N];block=i//N
    if sys.argv[2]=='test':run(h,['base','move','gray','thermal','thermal_two'],True)
    else:
        names=[t[0] for t in cases()]
        assert len(names)==32
        run(h,names[block*4:block*4+4])
