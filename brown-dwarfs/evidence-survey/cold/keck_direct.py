"""Physical short orbit test re-integrated from the linear sky proposal.

A single scrambled net covers shape, light selection and all inner-orbit
parameters. Match masses, frequencies and eccentricity distributions on
the two hosts. Common support checks and Gaussian quadrature in independent
files audit importance tails.
"""
import radial as rad
import vlight as vl
from vlight import Photo,raw_rvs,Spectra,write,qstats,nam
from vlight import np,sys,time,os,FULL,HERE,logsumexp,J,T,Y,RJ,qmc,product
from keck_hyper import integrate_k
BASE=HERE/'keck_joint'
RAW=FULL.parent/'keck_joint'
OPS={'zero':(False,0),'planet':(False,1),'star':(True,0),'both':(True,1),
     'faint':(False,2),'sub':(False,1),'smallA':(True,0),'smallBoth':(True,1),
     'ratio':(False,1),'massive':(False,1),'nomass':(False,1)}
def masses(z,b,active,slot):
    if not active:return np.zeros(len(z)),np.zeros(len(z))
    lo,hi=(.07,1.) if b in ('sub','smallA','smallBoth')else (13.,35.)if b=='massive'else (1.,13.)
    # Allocate more of the trials to the high-K tail. Use the exact
    # normalized density correction for this piecewise-linear map.
    if b=='ratio':lo,hi=.001,.10
    m=z[:,0].copy()
    x=np.where(m<.3,m*(.6/.3),.6+(m-.3)*(.4/.7))
    return lo*(hi/lo)**x,np.where(m<.3,np.log(2.),np.log(.4/.7))
def observer(z,mass,host,op):
    # The common eccentricity cap is passed in as a vector, computed
    # with both hosts' radius restrictions by choose().
    P=.5*80.**z[:,1]
    a=np.cbrt((mass+host)/J*(P/Y)**2)
    E=op
    return np.c_[P,z[:,2]*E,z[:,3]-.5,a*mass/(mass+host),2.*z[:,4]-1.,T*z[:,5:7]],a
def choose(obj,d,seed,power,branch,match):
    x,prob,dist,lp=rad.photopool(obj,seed,power)
    active,site=OPS[branch]
    z=d['free']
    assert z.shape[1]==14
    a,lA=masses(z[:,:7],branch,active,0)
    b,lB=masses(z[:,7:],branch,site,1)
    # Increase the chance of aligning the *new* long orbit with the
    # proposal. The estimate only affects computational efficiency.
    bb=b*88. if branch=='ratio'else b
    shift=((site==2)-.43+.40/3.)*bb/(155.**(2./3.))
    powerlaw=(J*(Y/d['P'])**2)**(1./3.)
    da=shift*float(rad.systems[obj.key]['plx_A'])/powerlaw
    m,adj,neg=rad.pair(obj,{**d,'a':np.maximum(0.,d['a']-da)},x,prob,dist)
    c=d['pars'].copy();c[:,7]=(c[:,7]+.5*neg)%1.;c[:,4]=(c[:,4]+c[:,7])%1.
    U=np.c_[c,m]
    scene=obj.scene
    first=40.+(scene.top-40.)*U[:,9]
    second=8.+(first-8.)*U[:,10] if not scene.logq else 8.*(first/8.)**U[:,10]
    if branch=='ratio':b=b*first
    stellar=obj.h.meta[2]*J
    params=dict(m1=first,m2=second)
    # In the primary test an identical e ~ U(0,0.5) applies to every
    # period and mass on either main body. Truncate only when < 3 Rj
    # (B) or < 6 Rj (A) is possible, and apply the strictest matched
    # eccentricity to both placements. The variable cut uses e <= .7.
    def cap(v,m,h,is_star):
        p=.5*80.**v[:,1]
        l=np.cbrt((h+m)/J*(p/Y)**2)
        s=1.-(6. if is_star else 3.)*RJ/l
        if match=='equal':
            l2=np.cbrt((stellar+m)/J*(p/Y)**2)
            l3=np.cbrt((first+m)/J*(p/Y)**2)
            s=np.minimum(1.-6.*RJ/l2,1.-3.*RJ/l3)
            if site==2:s=np.minimum(s,1.-3.*RJ/l)
        limit=np.minimum(.7 if match=='variable'else .5,s)
        assert limit.min()>.0
        return limit
    if active:
        v=z[:,:7]
        params['A'],params['relA']=observer(v,a,stellar,cap(v,a,stellar,True))
        params['massA']=a
    if site:
        host=first if site==1 else second
        v=z[:,7:]
        params['B'],params['relB']=observer(v,b,host,cap(v,b,host,False))
        params['massB']=b
    return U,params,adj-lA-lB,lp
def calculate(d,a,f,act,site):
    n=len(d['pi'])
    v,o,diff=vl.predict(f,a,d,act,site)
    beta=d['bK'][:,None]
    short=vl.hot(v,beta,f,site);wide=o*(d['fraction'][:,None]-beta)
    out=[];ns=[];ck=[]
    for j in range(0,n,6144):
        u=slice(j,j+6144)
        row,nodes,ref=integrate_k(f,short[u]+wide[u],short[u]-wide[u],f.rule,'std',n=52)
        out.append(row);ns.append(nodes);ck.append(ref)
    log={k:np.concatenate([a[k]for a in out])for k in out[0]}
    signs={k:np.concatenate([a[k]for a in ns])for k in ns[0]}
    info={k:max(r[k]for r in ck)for k in ck[0]}
    info['velocity']=diff
    usual,obs=vl.observables(f,site,d,v,o,act)
    for src,dest in [('s15','base'),('drift','shift'),('s075','tighter'),('s25','looser')]:
        assert max(abs(log[src]-usual[dest]))<1.e-6
    for k in ('keckA','keckB','vary','dominant','enhance','tie','share'):log[k]=usual[k]
    raw=np.zeros(n);info['rvs']=0.
    if act:
        raw=raw_rvs(a['A'])
        info['rvs']=max(abs(raw[:26]-raw_rvs(a['A'][:26],step=.5)))
        assert info['rvs']<.002
    return log,signs,raw,obs,info
def run(k,tag,b,source,rule,match,rep,N,M):
    t=time.time();name=f'{tag}_{source}_{rule}_{match}_{b}_{rep}'
    act,site=OPS[b]
    seed=nam('publicKeck_'+name)
    src=source if source in ('span','noPS')else 'std'
    x,info=rad.cube(k,src,N,rep,seed,20)
    obj=Photo(k,source)
    U,a,adj,lp=choose(obj,x,seed+2,M,b,match)
    mask=site
    if b=='nomass':
        # Test the fixed-subsystem approximation without shifting
        # any line weight. Restore the physical dark mass for velocities.
        saved=a['massB'];a['massB']=np.zeros(len(saved))
    d,checks=vl.project(obj,U,None,a,act,mask)
    if b=='nomass':a['massB']=saved
    d['ln']+=rad.LOG_ANGLE-x['ref']-adj
    f=Spectra(rule);f.rule=rule
    log,sign,rv,obs,stats=calculate(d,a,f,act,site)
    guard,q=vl.geometry(f,a,d,act,site)
    n=len(guard)
    d.update(guard=guard,m1=a['m1'],m2=a['m2'],raw=rv,origin_ix=x['it'],
             longP=d['L'][:,0],longE=d['L'][:,1],origin_row=np.arange(n),**obs,**q)
    for lab in ('A','B'):
        if lab in a:d[lab]=a[lab]
    z=np.zeros(n)
    rows=[]
    for cut in (5,8,0):
        ok=guard>=cut
        assert ok.any()
        for test,g in [('sky',z),('rvs',rv),('lines',log['s15'])]+list(log.items()):
            if cut!=5 and test not in ('sky','s15','s25','drift','hhalf','analog'):continue
            val=g if test in ('sky','rvs','lines','keckA','keckB')else g+rv
            w0=np.where(ok,d['ln']+val,-np.inf);l=logsumexp(w0)
            w=np.exp(w0-l)
            agg=np.bincount(x['it'],weights=w)
            row=dict(tag=tag,branch=b,act=int(act),site=site,rule=rule,match=match,test=test,cut=cut,rate=ok.mean(),mode=source,
                     ln=l-np.log(n),ess=1./(w@w),essouter=1./(agg@agg),peak=max(w),peakouter=agg.max(),half=abs(logsumexp(w0[:n//2])-logsumexp(w0[n//2:])),
                     light=lp,**info,**checks,**stats)
            if test in ('s15','sky','s25','hhalf','analog')and cut==5:
                for p in ('m1','m2','longP','longE','fraction','bG','bK','q','Bmass','BP','Be','Balpha','BK','Amass','AP','AK','deltaA','deltaB','deltaLong','guard'):
                    if p in d:vl.qstats(row,p,w,d[p])
            rows.append(row)
    BASE.mkdir(exist_ok=True);RAW.mkdir(exist_ok=True)
    # Retain the full weighted sky and orbital samples on the cluster.
    if tag not in ('preview','test'):
        keep=('s075','s15','s25','hhalf','hcauchy','drift','analog','vary')
        np.savez(RAW/(name+'.npz'),U=U,**d,**{'l'+k:log[k]for k in keep},**{'node'+k:r for k,r in sign.items()})
    write(BASE/(name+'.csv'),rows)
    g={r['test']:r for r in rows if r['cut']==5}
    print(name,'elapsed',time.time()-t,'sky',g['sky']['ln'],'L',g['s15']['ln']-g['sky']['ln'],'ESS',g['s15']['ess'],g['s15']['peak'],stats,flush=True)
def main():
    idx=int(os.getenv('SLURM_ARRAY_TASK_ID',0));tag,N,M,mode,rule,match,branches,first=sys.argv[1:9]
    ops=list(product(mode.split(','),rule.split(','),match.split(','),branches.split(',')))
    r,j=divmod(idx,len(ops));m,o,x,b=ops[j]
    run('w12',tag,b,m,o,x,r+int(first),int(N),int(M))
if __name__=='__main__':main()
