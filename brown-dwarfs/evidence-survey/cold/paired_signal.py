"""Where would a weak short-period displacement originate in J1316?

Models move one luminous component of either subsystem. In a matched
experiment, a scaled, opposite reflex orbit on the bright primary gives
exactly the same *photocentre separation* as a motion inside B. The
resolved profiles and absolute information are free to distinguish
them. A separate control mirrors a perturbation inside B to hold the
B2-B1 separation exactly fixed. Independent-orbit comparisons include
both A and B. All comparisons use the same physical subset on both sides.
"""
from paired_arc import *
from scipy.stats import qmc
RJ=71492./149597870.7
def params(arc,d,mt,which):
    host=mt*(d['frac'] if which==2 else 1.-d['frac'])
    beta=arc.L if which==2 else 1.-arc.L
    return dict(arc=arc,which=which,host=host,beta=beta,mt=mt,d=d)
def orbit(o,p,u,plx,mp,ecc=None,scale=1.):
    d=o['d'];m=o['host']
    orbit,mass,g,a=inner(d['h'],o['mt'],d['frac'],p,mp/m,'B'if o['which']==1 else 'C',u)
    reach=(m/J*(p/Y)**2)**(1./3.)
    if ecc is not None:
        g=g*(1.+orbit[:,1])/(1.+ecc)
        orbit[:,1]=ecc
    valid=(mp<.5*m)&(reach*(1.-orbit[:,1])>=3.*RJ)
    # The two node choices are equivalent when the line-of-sight
    # position is not measured. Reflection is a rotation by pi.
    orbit[:,3:]*=(np.sign(scale)*plx/pi)[:,None]
    return dict(par=orbit,guard=np.where(valid,g,0.),mp=mass,amp=a*plx/pi)
def draw(o,u,plx,law):
    q=.001*100.**u[:,0]
    mp=q/(1.+q)*o['host'] if law=='broad'else 13.**u[:,0]
    P=.5*600.**u[:,1]
    return orbit(o,P,u[:,2:7],plx,mp)
def copy(o,alt,u,plx,orig,factor):
    mp=orig['mp']*(alt['host']/o['host'])**(2./3.)*abs(factor)
    return orbit(alt,orig['par'][:,0]*Y,u[:,2:7],plx,mp,orig['par'][:,1],scale=factor)
def vector(o,signal):
    a=o['arc']
    r=a.c.project(predict(signal['par'],a.t))
    return np.c_[r,-r]if o['which']==1 else np.c_[0.*r,r]
def summary(t,z,ix,full=False):
    s={};ids=np.flatnonzero(ix)
    if not len(ids):return
    for key,x in t.items():
        l=x[ix];L=logsumexp(l);w=np.exp(l-L)
        s[key]=L-np.log(len(ids));s[key+'_ess']=1./(w@w);s[key+'_peak']=max(w)
        if full:
            left=ids<len(x)//2
            s[key+'_half']=logsumexp(l[left])-logsumexp(l[~left])
            for j,h in z.items():qstats(s,key+'_'+j,h[ix],w)
    s.update(used=len(ids))
    return s
def emit(rows,cells,t,z,guard,lab):
    for cut in (5.,8.):
        ok=guard>=cut
        q=summary(t,z,ok,True)
        rows.append(dict(**lab,limit=cut,accept=ok.mean(),**q))
        if cut==8.:continue
        for lo,hi in ((.5,10.),(10.,40.),(40.,100.),(100.,300.)):
            for m1,m2 in ((.0,1.),(1.,5.),(5.,9.),(9.,13.01),(13.01,500.)):
                pick=ok&(z['P']>=lo)&(z['P']<hi)&(z['m']>=m1)&(z['m']<m2)
                if sum(pick)<5:continue
                cells.append(dict(**lab,limit=cut,lo=lo,hi=hi,mlo=m1,mhi=m2,**summary(t,{},pick)))

def solve(pair,one,two,index,aidx,law,rho,U,sigma):
    s,k=pair.sky(sigma)
    A=pair.a;B=pair.b;da=pair.da;db=pair.db
    y=params(B,db,s['mb'],index)
    b=params(B,db,s['mb'],3-index)
    a=params(A,da,s['ma'],aidx)
    flux=y['beta']/a['beta']
    sb=draw(y,U,s['pi'],law)
    sc=copy(y,b,U,s['pi'],sb,-1.)
    aa=copy(y,a,U,s['pi'],sb,-flux)
    ind=draw(a,U[:,7:],s['pi'],law)
    # The signals match on sky at all common epochs, not only on
    # the actual scan angles. The full intensity likelihood is not
    # reduced to a single photocentre measurement.
    times=np.linspace(-2.7,2.8,19)
    p=predict(sb['par'],times)
    e=max(np.max(abs(p+predict(sc['par'],times))),
        np.max(abs(p*y['beta']+predict(aa['par'],times)*a['beta'])))
    assert e<1.e-7,e
    x=vector(a,aa);xt=vector(a,ind)
    yy=vector(y,sb);yc=vector(b,sc)
    assert max(abs(yy[:,B.n:]-yc[:,B.n:]).ravel())<1.e-7
    za,la=pointing(A,pair.x+x,da['j'],pair.i)
    zi,li=pointing(A,pair.x+xt,da['j'],pair.i)
    zb,lb=pointing(B,pair.y+yy,db['j'],pair.j)
    zc,lc=pointing(B,pair.y+yc,db['j'],pair.j)
    z0a=pair.za;z0b=pair.zb
    chk=0.
    if one:
        for C in two.values():
            for i in (0,5,12):
                xx=pair.x[i]+xt[i];tt=pair.y[i]+yy[i]
                test=direct(A,B,xx,tt,da['j'][i],db['j'][i],C.rho,pair.i,pair.j)
                ref=C.solve(zi,zb)[i]+li[i]+lb[i]
                chk=max(chk,abs(test-ref))
        assert chk<1.e-6,chk
    z=dict(P=sb['par'][:,0]*Y,m=sb['mp'],mEq=aa['mp'],amp=sb['amp'],ampEq=aa['amp'],
           mA=ind['mp'],Pa=ind['par'][:,0]*Y)
    g=dict(B=sb['guard'],other=sc['guard'],equal=aa['guard'],A=ind['guard'])
    d={}
    for r in rho:
        c=two[r]
        none=k+c.solve(z0a,z0b)
        aeq=k+la-pair.la+c.solve(za,z0b)
        ai=k+li-pair.la+c.solve(zi,z0b)
        ob=k+lb-pair.lb+c.solve(z0a,zb)
        mirror=k+lc-pair.lb+c.solve(z0a,zc)
        both=k+li-pair.la+lb-pair.lb+c.solve(zi,zb)
        if r==0.:assert max(abs(both-ai-ob+none))<1.e-7
        d[r]=dict(none=none,B=ob,A=ai,both=both,equal=aeq,other=mirror)
    return d,z,g,e,chk
def run(tag,index,primary,rep,level,repeat,laws,rho,sigma,pair=None):
    n=1<<level
    if pair is None:pair=Pair(rep,n)
    assert pair.N==n and pair.rep==rep
    CC={r:Coupling(pair,r) for r in rho}
    lab=pair.lab()
    seed=zlib.crc32(f'link33_{tag}_{index}_{primary}_{rep}_{level}_{repeat}'.encode())
    U=qmc.Sobol(14,seed=seed).random_base2(int(np.log2(repeat*n)))
    assert len(U)==repeat*n
    rows=[];cells=[]
    for law in laws:
        err=check=0.
        z=defaultdict(list);d={r:defaultdict(list)for r in rho};g=defaultdict(list)
        for k,u in enumerate(U.reshape(repeat,n,14)):
            data,r,q,e,c=solve(pair,k==0,CC,index,primary,law,rho,u,sigma)
            err=max(err,e);check=max(check,c)
            for v,t in data.items():
                for key,y in t.items():d[v][key].append(y)
            for key,y in r.items():z[key].append(y)
            for key,y in q.items():g[key].append(y)
        z=records(z);g=records(g)
        for r in rho:
            scores=records(d[r])
            for model,keys in [('Bonly',['B']),('photocentre',['B','equal']),('inside',['B','other']),('independent',['B','A','both'])]:
                if primary==1 and model in ('Bonly','inside'):continue
                guard=np.min([g[key]for key in keys if key!='both'],axis=0)
                x=dict(tag=tag,**lab,component=index,primary=primary,law=law,rho=r,sys=sigma,realization=seed,repeat=repeat,model=model,mirror_err=err,test=check)
                t={key:scores[key] for key in ['none']+keys}
                emit(rows,cells,t,z,guard,x)
                w=rows[-2]
                print(rep,index,primary,law,r,model,w['used'],*[round(w[k]-w['none'],5)for k in keys],flush=True)
    out=WIN/tag;out.mkdir(exist_ok=True)
    stem=f'{index}_{primary}_{rep}.csv'
    for key,v in [('signals',rows),('cells',cells)]:
        save(out/(key+'_'+stem),v,list(dict.fromkeys(j for a in v for j in a)))
if __name__=='__main__':
    tag,targets,primaries,power,repeat,laws,rho,sys1=sys.argv[1:9]
    pairs=list(product(map(int,targets.split(',')),map(int,primaries.split(','))))
    rep,i=divmod(int(os.getenv('SLURM_ARRAY_TASK_ID',0)),len(pairs))
    run(tag,*pairs[i],rep,int(power),int(repeat),laws.split(','),list(map(float,rho.split(','))),float(sys1))
