"""Scale checks for HD 164507 B, HIP 54597 B and Gl 618.1 B.

Single-source inversions of G, J and Ks are separate. Do not multiply
three empirical estimates of luminosity. For unresolved equal-age pairs
bound the G-band centroid response with explicit light dilution and
report a conservative mass-only envelope as a separate quantity.
"""
from iso import Coeval,load_tables,relation_grid,MS,evolve
from select_list import P,rd,save
from pathlib import Path
import numpy as np,sys,os
D=P/'data';W=P/'bol'/'benchmark'
AGES={'w27':(3.,5.9),'w14':(4.5,4.5),'w25':(.5,10.)}
def target(k):
    a=next(r for r in rd(P/'targets.csv')if r['key']==k)
    sid=a['b_id']
    b,=[r for r in rd(P/'input/perspective.csv')if r['source_id']==sid]
    c,=[r for r in rd(D/'infrared.csv')if r['source_id']==sid]
    assert float(c['angular_distance'])<.25 and c['ph_qual']=='AAA'
    pi=float(a['plx_A']);corr=5.*np.log10(pi/100.)
    return dict(key=k,source_id=sid,pi=pi,piB=float(b['parallax']),sep=float(c['angular_distance']),
                G=float(b['phot_g_mean_mag'])+corr,J=float(c['j_m'])+corr,K=float(c['ks_m'])+corr,
                Jerr=float(c['j_msigcom']),Kerr=float(c['ks_msigcom']))
def magnitude(grid,model,m,t):
    if model=='hybrid':
        L,Te=np.array([grid.value(np.log(t),x)for x in m]).T
        q=dict(L=L,T=Te)
        for k in ('G','J','K'):
            u,v=grid.rel[k].T
            q[k]=np.interp(L,u,v,left=99.,right=np.nan)
    else:
        q=evolve(t,model,grid,relation_grid(),m)
        # A sufficiently cold secondary is assigned zero light outside
        # the faint end of the empirical flux relation. Never extrapolate
        # luminosity or effective temperature outside a cooling grid.
        if model!='bhac':
            for k,rel in relation_grid().items():q[k][q['L']<rel[0,0]]=99.
    return q
def calculate(k,model,step):
    ref=target(k)
    grid=Coeval(model)if model=='hybrid'else load_tables(model)
    masses=np.arange(8.,110.+step*.1,step)
    masses=np.unique(np.r_[masses,.08*MS,.072*MS])
    period=1./float(next(r for r in rd(D/'spurious.csv')if r['source_id']==target('w27')['source_id'])['astro_circ_freq'])
    lo,hi=AGES[k];ages=np.unique(np.r_[np.geomspace(lo,hi,25),4.5])
    single=[];both=[]
    for age in ages:
        q=magnitude(grid,model,masses,age)
        info=dict(**ref,grid=model,dM=step,age=age,lo=lo,hi=hi)
        for band in ('G','J','K'):
            candidates=np.flatnonzero(np.isfinite(q[band]) & (q[band]<90.))
            vals=q[band][candidates];mag=ref[band]
            best=candidates[np.argmin(abs(vals-mag))]
            a=dict(**info,band=band,lower=vals.min(),upper=vals.max(),inside=int(vals.min()<=mag<=vals.max()),best=masses[best],
                   mag=q[band][best],T=q['T'][best],lum=q['L'][best],delta=mag-q[band][best])
            for w,tag in [(.30,'30'),(.50,'50')]:
                allowed=masses[abs(q[band]-mag)<=w]
                if len(allowed):a['lo'+tag]=min(allowed);a['hi'+tag]=max(allowed)
            single.append(a)
        i,j=np.tril_indices(len(masses));f=masses[i];s=masses[j]
        F=s/(s+f);prj=ref['pi']*np.cbrt((s+f)/MS*(period/365.25)**2)
        valid=np.isfinite(q['L'][i]+q['L'][j])
        for l in ('G','J','K'):
            valid&=np.isfinite(q[l][i]+q[l][j])
        if not valid.any():continue
        def combine(k,shift):
            v=q[k][i];u=q[k][j]+shift
            h=10.**(-.4*(u-v))
            return v-2.5*np.log10(1.+h),h/(1.+h)
        R,_=combine('J',0.);K,_=combine('K',0.)
        for shift in (0.,-.5,.5):
            A,fg=combine('G',shift)
            for band,tol in [('G',.5),('GJK',.5),('GJK',.30)]:
                use=valid&(abs(A-ref['G'])<=tol)
                if len(band)>1:use&=(abs(R-ref['J'])<=tol)&(abs(K-ref['K'])<=tol)
                data=dict(**info,shift=shift,tolerance=tol,bands=band,n=int(use.sum()),P=period)
                if use.any():
                    factor=abs(F-fg);x=prj*factor
                    r=np.argmax(np.where(use,x,-1.))
                    test=prj[use]*abs((s[use]*(1.-fg[use])-f[use]*fg[use])/(f[use]+s[use]))
                    assert max(abs(x[use]-test))<1.e-8
                    data.update(m1_lo=f[use].min(),m1_hi=f[use].max(),m1=f[r],m2=s[r],frac=fg[r],totalG=A[r],
                                totalK=K[r],alpha=x[r],alpha300=x[r]*(300./period)**(2./3.),
                                binary_upper=(prj[use]*F[use]).max(),
                                satellite_upper=(prj*F)[use&(s<=13.)].max(initial=0.))
                both.append(data)
    name=f'{k}_{model}_{step}.csv'
    W.mkdir(exist_ok=True)
    for tag,rows in [('single',single),('double',both)]:
        save(W/(tag+'_'+name),rows,list(dict.fromkeys(k for r in rows for k in r)))
    print(name,len(single),len(both),max(r.get('alpha',0.)for r in both))
if __name__=='__main__':
    models=sys.argv[1].split(',');step=float(sys.argv[2]);i,j=divmod(int(os.getenv('SLURM_ARRAY_TASK_ID','0')),len(models))
    calculate(list(AGES)[i],models[j],step)
