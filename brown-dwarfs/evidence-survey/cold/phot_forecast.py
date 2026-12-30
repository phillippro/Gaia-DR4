"""Pooled predictions from the physical binary fit. Relative Bb minus Ba.

Keep equally weighted TI source runs. Within a source, weight replicate
conditional posteriors by their conditional integrals. Use the actual
binary vector, even if a wavelength-dependent photocentre reverses sign.
"""
from radial import RAWQ,OUTQ,matrix
from photo import *
import datetime
FP=HERE/'forecast'
SKY={"w04":[4.885959070728061,40.31500464105529],"w09":[26.889573928499058,34.88612031780837],"w12":[134.6544150883778,27.1800629029469],"w21":[203.18049812137343,74.99587212621465]}
def sun_distance(k,jd):
    # Approximate Sun for ranking seasons. No observability guarantee.
    ra,dec=np.deg2rad(SKY[k]);d=jd-2451545.
    g=np.deg2rad(357.529+.98560028*d)
    L=np.deg2rad(280.459+.98564736*d+1.915*np.sin(g)+.020*np.sin(2*g))
    co=np.cos(ra)*np.cos(dec)*np.cos(L)+(np.sin(ra)*np.cos(dec)*.91748+np.sin(dec)*.39778)*np.sin(L)
    return float(np.degrees(np.arccos(co)))
def sample(k,mode):
    a=[];r=[];o=[]
    for rep in range(6 if mode in ('std','grey','son','sub','wide')else 4):
        name=filename(k,mode,rep)
        q=read(OUTQ/f'iso_{name}.csv')[0]
        with np.load(RAWQ/f'{name}.npz')as d:
            assert len(d['w'])==int(q['n'])>=65536
            assert abs(float(d['logz'])-float(q['condZ'])-float(q['phot']))<1.e-6
            a.append({t:d[t]for t in d.files if t not in ('U','w','LL','idx','logz')})
        r.append(float(q['delta']));o.append(int(q['origin']))
    w=np.exp(r-np.max(r))
    for i in (0,1):w[np.array(o)==i]/=2.*w[np.array(o)==i].sum()
    x={k:np.concatenate([b[k]for b in a])for k in a[0]}
    n=len(a[0]['pi'])
    assert len(x['pi'])==len(a)*n and np.isclose(w.sum(),1.)
    return x,np.repeat(w/n,n)
def main_masks(a,w):
    ratio=a['vel']/a['escape2']
    for rule,fac in [('flat',1.),('disk',(ratio<=1.).astype(float)),('soft',np.exp(-2.*ratio**2)/a['escape2']**2)]:
        v=w*fac
        if v.sum()>0.:yield rule,v/v.sum()
def table(k,mode,a,w):
    out=[]
    new={key:a[key]for key in 'm1 m2 age q period ecc alpha f rel peri Kepler bG bJ bK bW pi logL T1 T2 F vel proj escape2 jitA jitB dG dK'.split()}
    new['i_north']=np.degrees(np.arccos(-a['ci']))
    new['tilt']=np.degrees(np.arccos(abs(a['ci'])))
    new['blendK']=a['Kepler']*abs(a['F']-a['bK'])
    new['relmas']=a['pi']*a['rel']
    for band in ('G','K','J','W'):
        u=a['b'+band]
        new['contrast'+band]=2.5*np.log10((1.-u)/u)
    for rule,v in main_masks(a,w):
        d=dict(key=k,mode=mode,screen=rule,draws=len(v),below13=v@(a['m2']<13.),m1over80=v@(a['m1']>80.),
            m2over80=v@(a['m2']>80.),wide_ok=v@(a['vel']<a['escape2']),cool=v@a['cold'],flip=v@a['pin'],
            above5300=v@(a['period']>5300.),small_light=v@(a['bK']<.02),large_light=v@(a['bK']>.1))
        for n,t in new.items():qstats(d,n,v,t)
        opt=a['cold']<.5
        if (v@opt)>0:
            for name in ('contrastK','contrastG'):qstats(d,'cal_'+name,v*opt/(v@opt),new[name])
        out.append(d)
    return out
def orient3(a):
    node=a['node'];inc=a['ci'];w=a['omega'];R=a['rel']
    M=matrix(R,inc,node,w).reshape(-1,2,2)
    z=(R*np.sqrt(1.-inc*inc))[:,None]*np.c_[np.sin(w),np.cos(w)]
    N=np.concatenate((M,z[:,None,:]),axis=1)
    assert np.max(abs(N.transpose(0,2,1)@N/(R**2)[:,None,None]-np.eye(2)))<1.e-11
    return M,z
def kinematics(a,M,z,t):
    P,e,u=a['period'],a['ecc'],a['phase']
    b=shape(t,P,e,-P*u)
    c,s=b[:,0]+e,b[:,1]/np.sqrt(1.-e*e)
    vel=np.c_[-s,c*np.sqrt(1.-e*e)]*(T/(P*(1.-e*c)))[:,None]
    # Positive rel is Ba minus Bb. Reverse for companion PA.
    xy=-np.einsum('bij,bj->bi',M,b)*a['pi'][:,None]
    dv=np.einsum('bi,bi->b',z,vel)*KV/(1.-L_B)
    return xy,dv
def forecast(k,mode,a,w,rule):
    M,z=orient3(a)
    dK=2.5*np.log10((1.-a['bK'])/a['bK'])
    initial={'w12':[60637.57,60744.34],'w04':[60522.39818,60865.83244]}.get(k,[])
    times=[]
    for y in range(2027,2033):
        for m in range(1,13):
            dt=datetime.date(y,m,15)
            times.append((dt.isoformat(),float((dt-datetime.date(1858,11,17)).days)+.5))
    v0=None;out=[]
    for day,mjd in [(str(r),r)for r in initial]+times:
        jd=mjd+2400000.5;t=tcb(jd)
        xy,v=kinematics(a,M,z,t);x,y=xy.T;s=np.hypot(x,y)
        if v0 is None:
            v0=v
            theta=np.column_stack([a[i]for i in TRANS])
            e=check_rv(np.array([t]),np.array([.005]),theta[:3])
            assert e<1.e-5
            vel=orbit_rv(np.array([t]),np.array([.002]),theta[:100])[:,0]
            assert max(abs(vel-v[:100]))<2.e-6
            sky=np.vstack([(check.matrix(u)[:2]@check.orbit(np.atleast_1d(t),*u[:3])[0][0])for u in theta[:12]])
            assert np.max(abs(xy[:12]+sky*a['pi'][:12,None]))<1.e-6
        d=dict(key=k,mode=mode,screen=rule,date=day,mjd=mjd,elong=sun_distance(k,jd))
        angles(d,w,x,y)
        for name,u in [('east',x),('north',y),('sep',s),('split',abs(v)),('vBa',abs(v)*a['F']),('vk',abs(v*(a['F']-a['bK']))),
            ('change',abs((v-v0)*(a['F']-a['bK']))),('g_to_k',s*abs(a['bK']-a['bG']))]:
            qstats(d,name,w,u)
        for lim in (10,15,20,25,30,40,50,60,80,100):
            d['sep'+str(lim)+'prob']=w@(s>lim)
            for m in (3,5,7):d[f'r{lim}k{m}']=w@((s>lim)&(dK<m)&(a['cold']<.5))
        for lim in (3,5,10,15,20):
            d[f'v{lim}']=w@(abs(v)>lim)
            d[f'v{lim}k3']=w@((abs(v)>lim)&(dK<3.)&(a['cold']<.5))
        out.append(d)
    return out
def image(k,mode,a,w):
    # Unresolved centroid. Use W1 or K only as an explicit proxy for
    # the unknown flux fraction in the actual MIRI band.
    h=Photo(k,mode).h;M,z=orient3(a)
    out=[]
    for r in read(HERE/'field'/'miri_plate.csv'):
        if r['model']!='scale':continue
        t=float(r['t'])
        x=relative(h,a,t,{},ll.qrow(r,'pfE','pfN'))
        xy,_=kinematics(a,M,z,t)
        y=np.array(ll.qrow(r,'east','north'))
        se,sn,cov=ll.qrow(r,'se','sn','cov')
        for band,b in [('G',a['bG']),('K',a['bK']),('W',a['bW']),('zero',0.),('equal',.5)]:
            obs=x+xy*(b-a['F'])[:,None]
            for added in (0.,15.,30.):
                C=np.array([[se*se,cov],[cov,sn*sn]])+np.eye(2)*added**2
                v=obs-y
                e=np.einsum('bi,bi->b',v@np.linalg.inv(C),v)
                for law,q in main_masks(a,w):
                    d=q@v
                    S=C+(v-d).T@((v-d)*q[:,None])
                    out.append(dict(key=k,mode=mode,screen=law,proxy=band,date=r['date'],mjd=r['mjd'],atlas=r['atlas'],
                        added=added,east=-d[0],north=-d[1],zeta=np.sqrt(d@np.linalg.solve(S,d)),tail=q@np.exp(-.5*e),
                        logpred=logsumexp(-.5*e,b=q)-.5*np.linalg.slogdet(C)[1]-np.log(T)))
    return out
def main():
    idx=int(os.environ.get('SLURM_ARRAY_TASK_ID',0));z=sys.argv[1].split(',')
    k,mode=z[idx].split('.')
    a,w=sample(k,mode)
    FP.mkdir(exist_ok=True)
    rows=table(k,mode,a,w)
    write(FP/f'pooled_{k}_{mode}.csv',rows)
    print(k,mode,rows[0]['period50'],rows[0]['contrastK50'],rows[0]['wide_ok'],flush=True)
    if k=='w04':write(FP/f'miri_{k}_{mode}.csv',image(k,mode,a,w))
    out=[]
    for name,v in main_masks(a,w):
        if name=='flat' or name=='disk'and k in ('w04','w09'):out+=forecast(k,mode,a,v,name)
    write(FP/f'series_{k}_{mode}.csv',out)
    print(k,mode,len(out),flush=True)
if __name__=='__main__':main()
