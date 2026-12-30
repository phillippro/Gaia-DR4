"""Physical envelopes for photocentre mass functions under coeval cooling.

The overlap statistic is a feasibility check. The density of points on the
grid has no posterior interpretation. Empirical magnitudes are based on
other objects with measured luminosities. Their correlations matter, and
we never multiply them as separate likelihoods.
"""
from select_list import *
import numpy as np
import hashlib,math,zipfile,os,sys
from collections import defaultdict
COL=P/'bol';MS=1047.35
PHYSICAL=P/'physical'
KEYS=['w04','w09','w12','w21']
BANDS=['G','K','J','W1']
MODELS=['bhac','emp','p000','m050','p050']
def load_ref():
    f=rd(COL/'field.csv');x={}
    for k in BANDS:
        z=np.array([[float(r[t])for t in ('logL',k)]for r in f])
        x[k]=z[np.isfinite(z).all(1)]
    return x
def relation(u,x):
    # Robust local linear regression on log L, only in the measured
    # luminosity interval. Widen the kernel in sparsely populated regions.
    a,b=x.T;d=a-u;scale=max(.095,np.partition(abs(d),10)[10]/1.7)
    p=np.exp(-.5*(d/scale)**2);w=p.copy()
    B=np.c_[np.ones(len(a)),d]
    for i in range(6):
        c=np.linalg.solve((B.T*w)@B,(B.T*w)@b)
        err=b-B@c
        w=p/(1.+(err/.42)**2)
    return c[0],c[1],w.sum()**2/(w@w),scale,np.sqrt(np.sum(w*err**2)/w.sum())
def calibration():
    curve=[];residual=[]
    for k,x in load_ref().items():
        for q in np.linspace(min(x[:,0]),max(x[:,0]),481):
            a,b,n,sc,s=relation(q,x)
            curve.append(dict(band=k,L=q,m=a,slope=b,eff=n,radius=sc,scatter=s))
        for i,(u,y)in enumerate(x):
            z=np.delete(x,i,axis=0)
            if u<min(z[:,0])or u>max(z[:,0]):continue
            a,b,n,sc,s=relation(u,z)
            residual.append(dict(band=k,index=i,logL=u,observed=y,predicted=a,resid=y-a,eff=n,scatter=s))
    save(COL/'relation.csv',curve);save(COL/'validation.csv',residual)
def load_tables(model):
    if model in ('bhac','emp'):
        phot={}
        for p,k in [(D/'BHAC15_iso.GAIA','G'),(S/'paired'/'data'/'BHAC15_iso.2mass','K')]:
            for line in p.read_text().splitlines():
                if 't (Gyr)'in line:age=float(line.split('=')[-1])
                if not line.strip().startswith('0.'):continue
                h=list(map(float,line.split()))
                t=phot.setdefault((age,h[0]),[h[2],h[1],np.nan,np.nan,np.nan])
                assert t[0]==h[2]and t[1]==h[1]
                if k=='G':t[2]=h[-3]
                else:t[3:]=[h[8],h[6]]
        a=[(y,m*MS,*v)for (y,m),v in phot.items()if m<=.16]
        if model=='bhac':a=[x for x in a if np.isfinite(x).all()]
    else:
        z=D/'models'/'Son_evolution.zip'
        assert hashlib.md5(z.read_bytes()).hexdigest()=='41bcf462fb7945be62e44a7141802b10'
        with zipfile.ZipFile(z) as f:
            lines=f.read('RedDiamondback_Z'+model+'_age').decode().splitlines()
        a=[]
        for l in lines:
            x=l.split()
            if len(x)!=6 or not x[0][0].isdigit():continue
            q,m,L,T,g,r=map(float,x);a.append((q,m*MS,L,T))
    z=np.array(sorted(a));out={}
    for t in np.unique(z[:,0]):
        Q=z[z[:,0]==t,1:];assert (np.diff(Q[:,0])>0).all()
        out[t]=Q
    return out
def relation_grid():
    g=rd(COL/'relation.csv')
    return {k:np.array([[float(r['L']),float(r['m'])]for r in g if r['band']==k])for k in BANDS}
def evolve(age,model,tables,empirical,mass):
    # Interpolation is in mass and log age, bounded in both dimensions.
    tt=np.array(sorted(tables));a=tt[tt<=age+1.e-10][-1];b=tt[tt>=age-1.e-10][0]
    r=math.log(age/a)/math.log(b/a) if b>a else 0.
    def at(t):
        x=tables[t].T
        return np.asarray([np.interp(mass,x[0],m,left=np.nan,right=np.nan)for m in x[1:]])
    values=at(a)*(1.-r)+at(b)*r
    t,L=values[1],values[0]
    result=dict(mass=mass,L=L,T=t)
    for k in BANDS:
        if model=='bhac'and k in ('G','K','J'):y=values[['G','K','J'].index(k)+2]
        else:
            e=empirical[k]
            y=np.interp(L,*e.T,left=np.nan,right=np.nan)
        result[k]=y
    return result
def combine(y,z):
    # Return combined magnitude and the SECOND component's flux fraction.
    h=10.**(-.4*(z-y));return y-2.5*np.log10(1.+h),h/(1.+h)
def twins(q,m1,m2,s):
    a,b=q['mass'][m1],q['mass'][m2]
    T=a+b;F=b/T
    g,bg=combine(q['G'][m1],q['G'][m2]+s)
    k,bk=combine(q['K'][m1],q['K'][m2])
    wi,bw=combine(q['W1'][m1],q['W1'][m2])
    l=np.log10(10.**q['L'][m1]+10.**q['L'][m2])
    den=F-bg
    f=T*den**3
    with np.errstate(invalid='ignore',divide='ignore'):
        hk=(F-bk)/den;hw=(F-bw)/den
    return dict(first=a,second=b,F=F,beta=bg,betaK=bk,betaW=bw,f=f,rK=hk,rW=hw,logL=l,G=g,K=k,W1=wi,T1=q['T'][m1],T2=q['T'][m2])
def case(k,z,cat):
    age=float(cat['lo']),float(cat['hi'])
    return age[0],age[1],{x:float(z[x])for x in ('func05','func50','func95')},{x:float(cat[x])for x in ('G','K','logL')}
def alternate(k):
    z=rd(PHYSICAL/f'summary_{k}_0.csv')
    c=next(a for a in rd(COL/'obs.csv')if a['key']==k)
    return case(k,next(u for u in z if u['law']=='flat'),c)
def evaluate(k,model,step=.25):
    t0,t1,F,y=alternate(k);grid=load_tables(model);R=relation_grid()
    mass=np.arange(8.,121.+.1*step,step)
    # Endpoints of each model are admissible on their own grid.
    x=np.unique(np.r_[mass,.08*MS,80.])
    A,B=np.tril_indices(len(x));assert np.min(x[A]-x[B])>=0.
    ages=np.unique(np.r_[np.geomspace(.12,10.,53),t0,t1,.2,.3,.5,.8,1.,2.,3.,4.,5.,7.,8.,10.])
    rows=[];trace=[]
    choices=('direct','wide','tight','optical','light','faint','near80')
    for age in ages:
        q=evolve(age,model,grid,R,x)
        # Maximum unknown optical contrast allowed by a chosen magnitude
        # offset on the fainter component, without an ad hoc mass change.
        ii=np.where(np.isfinite(q['G'][A]+q['G'][B]+q['K'][A]+q['K'][B]))[0]
        if len(ii)==0:continue
        for delta,labels in [(0.,('direct','wide','tight','optical','near80')),(-.5,('light',)),(.5,('faint',))]:
            d=twins(q,A[ii],B[ii],delta)
            g=abs(d['G']-y['G']);ks=abs(d['K']-y['K'])
            if k=='w09':ks*=0. # probable contamination of 2MASS
            ll=abs(d['logL']-y['logL']) if k in ('w04','w12') else np.zeros(len(g))
            for cat in labels:
                a,b,c=(.86,.55,.24) if cat=='wide' else (.3,.18,.08)if cat=='tight' else (.55,.32,.14)
                metric=np.maximum.reduce([g/a,ks/b,ll/c]) if cat!='optical'else g/a
                ok=(d['f']>0.)&(metric<=1.)
                if cat=='near80':ok&=d['first']<=80.
                header=dict(key=k,grid=model,step=step,criterion=cat,age=age,age_ok=int(t0<=age<=t1),colour_shift=delta,
                           allowed=int(np.any(ok)),n=int(ok.sum()),supplied=len(g),minmass=min(d['second']),maxmass=max(d['first']),**F)
                if not np.any(ok):rows.append(header);continue
                ix=np.where(ok)[0];ff=d['f'][ix]
                best=ix[np.argmax(ff)]
                r=dict(**header,top=ff.max(),bottom=ff.min(),closest=np.min(abs(ff-F['func50'])),
                       reach05=int(ff.max()>=F['func05']),reach50=int(ff.max()>=F['func50']),reach95=int(ff.max()>=F['func95']))
                for nm in ('first','second','beta','betaK','T1','T2','G','K','logL','rK','rW'):r['top_'+nm]=d[nm][best]
                mask=ok&(d['f']>=F['func05'])&(d['f']<=F['func95'])
                r['overlap']=int(np.any(mask))
                if mask.any():
                    for name,z in d.items():
                        vec=z[mask];vec=vec[np.isfinite(vec)]
                        if len(vec):r[name+'_lo']=vec.min();r[name+'_hi']=vec.max()
                rows.append(r)
                if cat=='direct' and abs(age-round(age))<1.e-8:
                    for nm in ('func05','func50'):
                        h=ix[np.argmin(abs(ff-F[nm]))]
                        trace.append(dict(key=k,grid=model,age=age,target=nm,want=F[nm],**{n:x[h] for n,x in d.items()}))
    return rows,trace
def profile(k,v,rule,rows,inside):
    a=[r for r in rows if r['criterion']==rule and (r['age_ok']or not inside)]
    z=[r for r in a if r['allowed']]
    d=dict(key=k,grid=v,criterion=rule,age_cut=int(inside),n=len(a),valid=len(z),step=a[0]['step'],
           func05=rows[0]['func05'],func50=rows[0]['func50'],func95=rows[0]['func95'])
    if z:
        best=max(z,key=lambda x:x['top'])
        d.update({nm:best[nm]for nm in best if nm.startswith('top')})
        d['top_age']=best['age']
        d['closest']=min(t['closest']for t in z)
        for nm in ('reach05','reach50','reach95','overlap'):
            d[nm]=max(t[nm]for t in z)
        for nm in ('age','first','second','beta','betaK','betaW','rK','rW','logL','G','K','T1','T2','f'):
            for tag,fn in [('_lo',min),('_hi',max)]:
                x=[r.get(nm if nm=='age'else nm+tag)for r in z if r['overlap']]
                x=[p for p in x if p is not None and np.isfinite(p)]
                if x:d[nm+tag]=fn(x)
    return d
def dump(path,r):
    save(path,r,names=list(dict.fromkeys(k for x in r for k in x)))
def main():
    if sys.argv[1]=='prepare':return calibration()
    k=int(os.getenv('SLURM_ARRAY_TASK_ID',0))
    step=float(sys.argv[1])
    sets=sys.argv[2].split(',') if len(sys.argv)>2 else MODELS
    i,j=divmod(k,len(sets));key=KEYS[i];model=sets[j]
    x,y=evaluate(key,model,step)
    out=[profile(key,model,cat,x,i) for i in [True,False]for cat in sorted(set(r['criterion']for r in x))]
    path=COL/(str(step)+'_'+key+'_'+model)
    dump(str(path)+'_range.csv',out)
    # The age by age table is useful as an audit trail. Export just the
    # main prescription since the full envelope is stored for every rule.
    dump(str(path)+'_age.csv',[r for r in x if r['criterion']=='direct'])
    if y:dump(str(path)+'_check.csv',y)
    print(key,model,step,len(x),[(r['criterion'],round(r.get('top',-1),2))for r in out if r['age_cut']],flush=True)
if __name__=='__main__':main()
