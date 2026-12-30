"""Propagate alternative masses of B in both the sky baseline and the orbit.

Reweight the anchor and the independent A-companion model separately.
The additional orbital elements of B never reuse those of A. When the
wide-pair acceleration prior changes, divide each B test by the weight
of that modified baseline. The velocities themselves cancel exactly in
this conditional change of measure.
"""
from residual_path import *

def system_mass(key,frame,m):
    original=ll.SCALES[key]
    try:
        ll.SCALES[key]=original[0],m
        h=build(key,frame)
    finally:
        ll.SCALES[key]=original
    assert abs(h.meta[3]*J-m)<1.e-7
    return h

def sat(u,MB,band,law,trial=None):
    if trial is None:p=10.*30.**u[:,0] if band=='wide'else .5*80.**u[:,0]
    else:p=np.full(len(u),trial*(1.-vf.LB))
    mass={'ratio':MB*.001*100.**u[:,1],'heavy':13.**u[:,1],'edge':np.full(len(u),13.)}[law]
    a=np.cbrt((MB+mass)/J*(p/vf.Y)**2)
    e=u[:,2]*np.maximum(0.,np.minimum(.70,1.-3.*.000477895/a))
    axis=a*mass/(MB+mass)
    x=np.c_[p/(1.-vf.LB),e,u[:,3]-.5,axis,2.*u[:,4]-1.,T*u[:,5],T*u[:,6]]
    if trial is None and law=='ratio':
        x0,m0=inner(band,None,u,MB)
        assert max(abs(x0-x).max(),max(abs(m0-mass)))<1.e-9
    return x,mass

def run(tag,config,rep,power):
    t0=monotonic()
    key,case,band=config.split('/')
    frame='orbitacc'
    seed=vf.nums(f'mass_path_{config}_{rep}_{power}_{tag}')
    rg=np.random.default_rng(seed)
    f=vf.STORE/'bridged'/f'{key}_{case}_{frame}_planet_{band}_{rep}.npz'
    b=vf.OUT/'bridged'/('fit_'+f.stem+'.csv')
    row,=vf.rd(b)
    with np.load(f)as s:a=s['a']
    n=len(a)
    assert int(row['N'])==n
    t=Residual(key,case,frame,'planet',band,rg,rep)
    z1=t.extra(a)[1]
    z0=t.extra(t.sample(n))[1]
    N=1<<power
    assert not N%n
    sel=np.tile(np.arange(n),N//n);rg.shuffle(sel)
    u=qmc.Sobol(7,seed=seed).random_base2(power)
    period=None
    if key=='w27':
        period=1./float(next(r for r in vf.rd(HERE/'data/spurious.csv')if r['source_id']==systems[key]['b_id'])['astro_circ_freq'])
    rows=[]
    for MB in ([50.,60.,80.]if key=='w25'else [50.,80.]):
        h=system_mass(key,frame,MB)
        for extra,z in enumerate([z0,z1]):
            flag=t.flag+4*extra
            old=solve(t.h,z,flag)
            new=solve(h,z,flag)
            qr=checks(h,z,new,flag)
            L=new[:,0]-old[:,0]
            base=vf.logmean(L)
            if MB==50.:assert max(abs(L))<1.e-7
            q0=vf.norm(L)
            for label,clock in ([(band,None),('published',period)]if period else [(band,None)]):
                for law in ('ratio','heavy','edge'):
                    pred,mass=sat(u,MB,band,law,clock)
                    zz=z[sel];zz[:,9:16]=pred
                    both=solve(h,zz,flag+2)
                    zz[:,14]+=np.pi
                    flip=solve(h,zz,flag+2)
                    qr=max(qr,checks(h,zz,flip,flag+2))
                    v=np.logaddexp(both[:,0],flip[:,0])-np.log(2.)-old[sel,0]-base
                    q=vf.norm(v)
                    vfilt=np.bincount(sel,weights=q,minlength=n)
                    r=dict(key=key,case=case,frame=frame,band=band,MB=MB,prior=law,scan=label,extra_A=extra,
                       n0=n,N=N,rep=rep,seed=seed,acc0=t.h.meta[5],acc=h.meta[5],base=base,anchor=1./(q0@q0),
                       anchor_new=1./(vfilt@vfilt),qr=qr,logz=vf.logmean(v),ess=1./(q@q),peak=max(q),Z_A=float(row['Z']),
                       halves=abs(vf.logmean(v[:N//2])-vf.logmean(v[N//2:])),prob_gt_5=q@(mass>5.))
                    for name,x in [('m',mass),('alpha',pred[:,3]*new[sel,1]),('e',pred[:,1]),('Ptcb',pred[:,0])]:vf.qstats(r,name,x,q)
                    if period:
                        ix=abs(1./pred[:,0]-1./period)*np.ptp(h.data[h.data[:,7]==1.,0])<1.
                        r.update(clock=period,prior_in_band=ix.mean(),posterior_in_band=q@ix)
                    rows.append(r)
    assert max(r['qr'] for r in rows)<2.e-5
    out=vf.OUT/tag;out.mkdir(exist_ok=True)
    for r in rows:r['sec']=monotonic()-t0
    vf.save(out/f'{key}_{case}_{band}_{rep}.csv',rows)
    print(config,rep,n,N,len(rows),rows[-1]['sec'],max(r['qr'] for r in rows),
          [(r['MB'],r['scan'],r['prior'],round(r['logz'],4),int(r['ess'])) for r in rows if r['extra_A']],flush=True)
if __name__=='__main__':
    tag,configs,power=sys.argv[1:4]
    items=configs.split(',')
    rep,j=divmod(int(os.getenv('SLURM_ARRAY_TASK_ID',0)),len(items))
    run(tag,items[j],rep,int(power))
