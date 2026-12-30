"""Posterior predictive distributions for differential LP 312-49 velocities.

Fixed illustrative shifts are a sensitivity grid, not repeated measurements.
Envelope cases deliberately allow extreme stellar masses and flux ratios.
Both astrometric node solutions have identical weight.
"""
from follow import *
from scipy.special import ndtr
OO=HERE/'physical'/'keck'
L_B=1.550519768e-8
JREF=ll.JD-(ll.JD-2443144.5003725)*L_B-6.55e-5/86400.
def tcb(bjd):return (bjd-JREF)/(1.-L_B)
def points():
    rows=read(HERE/'nirspec'/'slit.csv');use=[v for v in rows if v['name']=='w12B']
    data={r['i']:r for p in (HERE/'nirspec').glob('nod??.csv')for r in read(p)}
    out=[]
    for z in 'NM':
        d=[u for u in use if u['setup'].startswith(z)]
        t=np.array([float(data[v['i']]['bjd'])for v in d])
        w=np.array([float(v['snr'])**2 for v in d]);w/=w.sum()
        out.append((tcb(w@t),len(d),max(t)-min(t)))
    return out
def orientation(h,a):
    x,z=ti(h,a)
    # Sign flips the full velocity history, including the difference.
    # Use z1>=0 for a fixed convention and integrate over reversal later.
    z[z[:,0]<0]*=-1.
    return x,z
def kdata(h,a):
    M,z=orientation(h,a)
    (t0,count0,span0),(t1,count1,span1)=points()
    x,v=track(a,M,z,t0)
    y,q=track(a,M,z,t1)
    # Independently check dz/dt of the actual photocentric orbit.
    step=.001
    for t,vel in [(t0,v),(t1,q)]:
        f=lambda t:np.sum(z*shape(t,a['BP'],a['Be'],a['Bepoch']),axis=1)
        v0=KV*(f(t+step)-f(t-step))/(2.*step)/a['pi']
        assert np.max(abs(v0-vel)/(1.+abs(vel)))<1.e-6
    return v,q
def cond(h,a):
    physical(h,a)
    v,q=kdata(h,a);dv=q-v
    # m2 <= m1 and flux fraction<=mass fraction on the normal branch.
    # The mass function bounds the light dilution at any fixed total mass.
    f=a['func'];M=a['Bmass']
    W=weights(h,a)
    masks=[('phot',np.ones(len(q),bool),dv,v,q)]
    for max_mass in [160.,210.,300.]:
        # Envelope 1: RV follows the dominant, more massive component.
        # Envelope 2: arbitrary but time-independent light/line weighting.
        # Envelope 3: time-variable positive weights or switching components.
        frac=(f/max_mass)**(1./3.)
        ok=frac<=.5
        scale=.5/frac
        r=np.abs(dv)*(1.-frac)/frac
        # With fraction F=m2/M, vx=(F-lambda)*vrel. The extremes
        # occur at lambda in {0,1} and F at an interval endpoint.
        vv=np.max(np.abs(np.stack([(u-b)*q/frac-(u-c)*v/frac
           for u in (frac,.5)for b in (0.,1.)for c in (0.,1.)])),axis=0)
        masks.extend([('heavy'+str(int(max_mass)),ok,dv*scale,v*scale,q*scale),
           ('either'+str(int(max_mass)),ok,r,np.abs(v)*(1.-frac)/frac,np.abs(q)*(1.-frac)/frac),
           ('swap'+str(int(max_mass)),ok,vv,np.abs(v)*(1.-frac)/frac,np.abs(q)*(1.-frac)/frac)])
    summaries=[];checks=[]
    for mode,ok,delta,rv1,rv2 in masks:
        if not ok.any():continue
        w=ok.astype(float)/ok.sum()
        r=dict(case=h.name,m=h.mask,mode=mode,N=len(q),support=np.mean(ok))
        for b,j in [('d',abs(delta)),('v1',abs(rv1)),('v2',abs(rv2)),('P',a['BP']),('mt_min',8.*f),('func',f)]:
            qstats(r,b,w,j)
            r[b+'99']=np.percentile(j[ok],99.)
        for cut in (1.,2.,3.,4.,5.,6.):r['d_gt_'+str(int(cut))]=np.dot(w,abs(delta)>cut)
        summaries.append(r)
        for err in (.4,.75,1.,1.5,2.,3.):
            for observed in (4.,5.,5.5,6.,6.5,7.):
                # Probability of exceeding the absolute observed shift.
                g=ndtr((delta-observed)/err)+ndtr((-delta-observed)/err)
                k=np.logaddexp(-.5*((delta-observed)/err)**2,-.5*((delta+observed)/err)**2)-np.log(2.*err*np.sqrt(T))
                ln=logsumexp(k,b=w)
                y=np.exp(k-ln)*w
                r=dict(case=h.name,m=h.mask,mode=mode,shift=observed,sigma=err,neffective=1./(y@y),
                    peak=y.max(),tail=np.dot(w,g),ln_density=ln)
                if observed==5.5:
                    for b,j in [('d',abs(delta)),('P',a['BP']),('e',a['Be']),('M',M),('amp',a['Balpha'])]:
                        qstats(r,b,y,j)
                checks.append(r)
    return summaries,checks
def main():
    idx=int(os.environ.get('SLURM_ARRAY_TASK_ID',0))
    opts=sys.argv[1].split(',')
    k=opts[idx];c='w12-fine-deltaPi'
    if k!='gaia':c+='-ps' if k=='ps'else '-ps-tm'if k=='tm'else '-ps-tm-wise'+(''if k=='wise'else '-'+k)
    h,a,ln=load_base(c,2)
    print(c,points(),ln,flush=True)
    r,s=cond(h,a)
    OO.mkdir(exist_ok=True)
    write(OO/f'compare_{k}.csv',r);write(OO/f'tail_{k}.csv',s)
    print(r[0])
if __name__=='__main__':main()
