"""Evidence stress tests on original data and explicitly separate visibility peak substitutions."""
from sample import *
from draws import load,write,quant,ess
import sys
def designs():
    return [('206893','year','era',0.),
            ('206893','floor23','base',0.),
            ('206893','order6year','era',0.),
            ('206893','softall','base',0.),
            ('190406','year','era',0.),
            ('4747','bothwide','coldG',0.),
            ('4747','bothbound','coldG',.4),
            ('4747','alt22','coldG',.4),
            ('4747','altpair','coldG',.4)]
def setup0(k,label):
    if label=='order6year':
        from omissions import modified
        d=modified(k,'all6',[])
    else:d=config(k)
    if label in ('year','order6year'):d['era']=True
    def widen(t,sd,alt=False):
        ix,=np.flatnonzero(abs(d['ti']-t)<1.e-6)
        assert d['cams'][ix]=='GRAVITY'
        s=slice(2*ix,2*ix+2)
        if alt:
            r=next(csv.DictReader(open(D/'gravity'/('peaks_4747_'+str(int(t))+'.csv'))))
            assert r['variant']=='nominal' and r['mode']=='file'
            d['xy'][s]=float(r['east']),float(r['north'])
            d['ci'][s,s]=np.eye(2)*sd**2
        else:d['ci'][s,s]+=np.eye(2)*sd**2
    if label=='floor23':widen(60127.218,.25)
    if label=='softall':
        for t in d['ti'][d['cams']=='GRAVITY']:widen(t,.10)
    if label in ('bothwide','bothbound'):
        for t in [59802.384,60146.341]:widen(t,2.)
    if label in ['alt22','altpair']:
        widen(59802.384,.6,True)
        if label=='altpair':widen(60146.341,.6,True)
    return d
def options():
    out=[]
    for i,(k,l,p,b) in enumerate(designs()):
        for j in ([1,2] if l=='bothbound' else [0,1,2] if k=='4747' else [0,1,2,3]):
            out.append((i,j))
    return out
def fit(q):
    opts=options();rep=q//len(opts);i,j=opts[q%len(opts)]
    k,l,p,h=designs()[i];d=setup0(k,l)
    run(k,j,823129+q,630+125*rep,'rwalk' if rep==0 else 'rslice',
        1.-.12*rep,p,None,'era%02d'%i,.047,83,d,hill=h)
def check():
    out=[]
    for i,(k,l,p,b) in enumerate(designs()):
        d=setup0(k,l);m=Model(k,data=d)
        for h in ('','A','B','AB'):
            u=Posterior(m,h,preset=p)
            assert not d.get('era',False) or (len(set(m.cam[m.isgr]))>1 and u.fixed[u.q+4]==.08)
            jac=u.verify()
            y=np.random.default_rng(9015+i).uniform(.35,.65,(7,u.dim))
            prob,X=u.batch(y,True);best=0.
            for x in X[np.isfinite(prob)]:
                jl=m.chi(x[:u.q],x[u.q:],h)[-1]
                test=m.score(x[:u.q],h,x[u.q:])[0]
                best=max(best,abs(jl-test))
            out.append(dict(hd=k,label=l,h=h,jac=jac,max_delta=best,n=np.isfinite(prob).sum()))
            assert best<1.e-5
    print('verified',len(out),'models',max(v['max_delta'] for v in out))
    write('era_check',out)
def summary():
    rows=[]
    for i,j in options():
        k,l,p,b=designs()[i]
        X,M,w,z,Z,E=load(k,j,['era%02d'%i],2);h=HOSTS[j]
        m=Model(k,data=setup0(k,l))
        lab='bothwide' if l=='bothbound' else l
        ref=next((v['logz'] for v in rows if v['label']==lab and v['hd']==k and v['model']==0),z)
        r=dict(hd=k,label=l,preset=p,hill=b,model=j,logz=z,delta=z-ref,spread=np.ptp(Z),z1=Z[0],z2=Z[1],
               noise=quant(X[:,m.nw+7*len(h)],w,.5),ess=ess(w))
        if 'B' in h:
            period=M[:,8+3*h.index('B')]
            r.update(P=quant(period,w,.50),p470_540=w@((period>=470.)&(period<=540.)),near277=w@(abs(period/277.59-1.)<.05))
        rows.append(r)
    write('era',rows)
if __name__=='__main__':
    if sys.argv[1]=='verify':check()
    elif sys.argv[1]=='summary':summary()
    else:fit(int(sys.argv[1]))
