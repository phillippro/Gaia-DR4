"""Fresh paired dark-companion injections on the 13 previously selected hosts.
Independent random draws, same observed epochs and detection statistic.
"""
import os
from cone import rotate
from physics import *
from conditional import limit
sys.path.insert(0,str(EPOCH.parent))
import census as c

def trials(j,h,o,st,N,t,i,y,err,seed):
    rng=np.random.default_rng(seed+100*j)
    s=star(t);M,R,m,pi=s
    assert N%256==0 and pi*5<=np.sqrt(2)*365.25
    # Same random geometry and wild signs for the two mass regimes.
    u=rng.uniform(0.,1.,N)
    mj=np.stack([10.**u,.1*5.5**u])
    P=2**rng.uniform(.5,2.5,N)
    w,node,phase=rng.uniform(0,2*np.pi,(3,N))
    ci=rng.uniform(-1.,1.,N)
    ecc=rng.uniform(0,.7,N)
    crit=float(st['critical_score'])
    z=o['z'];score,idx,_=c.power(o,z)
    res=c.project(o['Q'][idx[0]],z) if int(st['flag']) else z
    noise=c.wild(o,rng,N,res=res)
    K=64
    zz,ff=rng.uniform(0,2*np.pi,(2,N,K))
    lam,si,dot=rotate(i,ci[:,None],zz,ff)
    lam=abs(lam);cosf=abs(dot)
    match=sum(np.exp(-.5*((lam-v)/err)**2) for v in (y,-y,360.-y))
    Pspin=pmax(t)*si; Pbr=365.25*np.sqrt((R*RSUN)**3/M)
    measured=spin(t)
    # A deliberately broad provisional rotation constraint. Catalogue entries
    # can share data with vsini and the obliquity measurement.
    if np.isfinite(measured) and measured<=pmax(t):
        period_weight=np.exp(-.5*(np.log(Pspin/measured)/.20)**2)
    else:
        period_weight=1.
    dist=float(st['dist_pc'])
    saved=[]
    for fac in (1.,4.):
        po=P*fac;Pd=po*365.25
        al=((M+mj*JUP)/M)**(1/3)*(Pd/pi)**(2/3)
        amp=1000./dist*mj*JUP*(po/(M+mj*JUP))**(2/3)
        assert np.allclose(amp,al*(M*(pi/365.25)**2)**(1./3.)*mj*JUP/(M+mj*JUP)*1000./dist)
        flags=np.zeros((2,N),bool);rec=flags.copy()
        for l in range(0,N,256):
            b=slice(l,l+256)
            A=2*np.pi*o['t'][:,None]/po[b]+phase[b]
            E=A.copy()
            for _ in range(10):
                E-=(E-ecc[b]*np.sin(E)-A)/(1.-ecc[b]*np.cos(E))
            assert np.max(abs(E-ecc[b]*np.sin(E)-A))<1.e-8
            x=np.cos(E)-ecc[b];y0=np.sin(E)*np.sqrt(1-ecc[b]**2)
            ra=x*np.cos(w[b])-y0*np.sin(w[b])
            dec=(x*np.sin(w[b])+y0*np.cos(w[b]))*ci[b]
            a=o['E'][:,None]*np.cos(node[b])+o['N'][:,None]*np.sin(node[b])
            q=-o['E'][:,None]*np.sin(node[b])+o['N'][:,None]*np.cos(node[b])
            proj=(ra*a+dec*q)/o['s'][:,None]
            for k in range(2):
                sc,ids,_=c.power(o,noise[:,b]+proj*amp[k,b])
                win=o['per'][ids]
                flags[k,b]=(sc>crit)&((win<.85)|(win>1.15))
                rec[k,b]=flags[k,b]&(abs(np.log(win/po[b]))<=np.log(1.25))
        tar=core(s,mj,Pd,ecc)
        g,B,C,q,pc,gr=tar
        u=eps(tuple(np.asarray(param)[...,None] for param in tar),Pspin)
        L=mj/m*np.sqrt((1.-ecc**2)*al)
        ok=((L[...,None]>=10.*(1+q/Pspin))&(((1.-ecc)*al)[...,None]>=5.)&
             (Pspin>=Pbr)&(g[...,None]*365.25e9*cosf>=1.))
        fixed=ok&(u>=3.)
        variants=[('unweighted',np.ones((2,N))),('reference',(fixed*match).mean(-1)),
           ('spin_data',(fixed*match*period_weight).mean(-1)),
           ('inclination_and_GR',((fixed&(u*cosf>=3.)&(gr[...,None]>3.))*match).mean(-1)),
           ('small_kq',((ok&(eps((g[...,None],B*.3,C[...,None]*.3,q),Pspin)>=3.))*match).mean(-1)),
           ('large_kq',((ok&(eps((g[...,None],B*2.,C[...,None]*2.,q),Pspin)>=3.))*match).mean(-1))]
        for name,a in variants:
            for k,mass in enumerate(['1-10','0.1-0.55']):
                w0=a[k];total=w0.sum()
                eff=w0@flags[k]/total if total else np.nan
                se=np.linalg.norm(w0*(flags[k]-eff))/total if total else np.nan
                ess=total**2/(w0@w0) if total else 0.
                saved.append(dict(host=h,window='short' if fac==1 else 'long',mass_grid_mj=mass,model=name,
                    motion_flag=int(st['nonannual']),trials=N,ess=ess,efficiency=eff,simulation_se=se,
                    period_recovery=(w0@rec[k])/total if total else np.nan,
                    weighted_mean_mass_mj=w0@mj[k]/total if total else np.nan,
                    rotation_weighted=int(name=='spin_data' and np.isscalar(period_weight)==False)))
    return saved

def main():
    S=by(EPOCH/'gaia_hosts.csv'); A=by(HERE/'host_limits.csv'); T=by(HERE/'stellar.csv','pl_name')
    I=by(RESULT.parent/'raw/transit.csv','pl_name')
    matched=next(r for r in read(HERE/'cone_matched.csv') if r['comparison']=='cone + subjovian')
    hosts=matched['host_names'].split(' | ')
    assert len(hosts)==13
    old=os.getcwd();os.chdir(EPOCH.parent);data=c.epochs();os.chdir(old)
    rows=[]
    for j,h in enumerate(hosts):
        st=S[h];a=A[h];i=np.deg2rad(num(I[st['planet']]['pl_orbincl']))
        o=c.system({'period_d':num(st['period_d'])},data[st['source_id']])
        s=trials(j,h,o,st,4096,T[st['planet']],i,num(a['abs_lambda']),num(a['lambda_error']),129501)
        rows.extend(s)
        print(h,[(r['window'],r['mass_grid_mj'],round(r['efficiency'],4),round(r['ess']))for r in s if r['model']=='reference'],flush=True)
    save('continuous_hosts.csv',rows)
    summaries=[]
    for period in ['short','long']:
        for name in dict.fromkeys(r['model'] for r in rows):
            z=[r for r in rows if r['window']==period and r['model']==name]
            good=[h for h in hosts if min(r['ess'] for r in z if r['host']==h)>=32]
            for label in ('1-10','0.1-0.55'):
                v=[r for r in z if r['host'] in good and r['mass_grid_mj']==label]
                if not v:continue
                efficiency=np.array([r['efficiency']for r in v]);k=sum(r['motion_flag'] for r in v)
                summaries.append(dict(window=period,model=name,mass_grid_mj=label,hosts=len(good),observed=k,
                      expected=efficiency.sum(),exp_recovered=sum(r['period_recovery'] for r in v),
                      simulation_se=np.linalg.norm([r['simulation_se'] for r in v]),minimum_ess=min(r['ess']for r in v),
                      conditional_upper95=limit(k,efficiency),host_names=' | '.join(good)))
                print(period,name,label,len(good),k,round(efficiency.sum(),3),flush=True)
    save('continuous_tests.csv',summaries)
if __name__=='__main__':main()
