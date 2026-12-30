"""Conditional Gaia image comparison at the independent J1316 TESS timing.

No TESS likelihood enters these weights. Hold the barycentric conjunction
clock and the relative displacement of the two reference photocentres
fixed. The sign of the trial velocity is not selected on these data.
A second model allows an independent planet around A.
"""
from rotation_restrict import *
from dip_external import P14,E14
LB=1.550519768e-8
JDref=2455197.5+7.5*Y
Tref=JDref-(JDref-2443144.5003725)*LB-6.55e-5/86400.-2457000.
MODES=dict(circular=0.,apocentre=.69,shifted=.69)
def event(o,u,par,mp,mode,equiv=1.):
    e=MODES[mode]
    n=len(u)
    dx=np.zeros(n);dy=dx.copy()
    if mode=='shifted':
        dx=(u[:,0]-.5)*.16;dy=(u[:,1]-.5)*.16
    period=P14+(dy-dx)/116.
    centre=E14+dx
    tcb=period/(1.-LB)
    phase=(.5+(Tref-centre)/period+.5)%1.-.5
    reach=(o['host']/J*(tcb/Y)**2)**(1./3.)
    # Central edge-on conjunction at apocentre. The line-of-sight
    # orientation at the transit is fixed. The node remains uniform.
    v=np.c_[np.zeros(n),np.full(n,.5),np.full(n,.75),u[:,2],phase+.5]
    orb=orbit(o,tcb,v,par,mp,ecc=np.full(n,e),scale=equiv)
    orb['K']=2.*np.pi*reach*149597870700./(tcb*86400.)*(mp/o['host'])/np.sqrt(1.-e*e)
    orb['Tc']=centre;orb['period']=period;orb['axis']=reach
    orb['scale']=o['host']
    return orb
def verify(a,b,aa,sb):
    x=np.linspace(-4.,6.,23)
    p=predict(aa['par'],x)*a['beta']+predict(sb['par'],x)*b['beta']
    err=max(abs(p.ravel()))
    # Propagate back to the stated TDB conjunction with the TCB clock.
    for v in (aa,sb):
        for n in (0,116):
            dt=(v['Tc']+n*v['period']-Tref)/(Y*(1.-LB))
            r=v['par']
            phase=r[:,2]+dt/r[:,0]
            err=max(err,max(abs(phase-np.floor(phase)-.5)))
            xy=r[:,3:].reshape(-1,2,2)[:,0,:]*(1.+r[:,1,None])
            err=max(err,max(np.linalg.norm(xy,axis=1)))
    assert err<2.e-7,err
    return err
def result(g,v,sel):
    h={}
    if not any(sel):return h
    for key,z in g.items():
        a=z[sel];l=logsumexp(a);w=np.exp(a-l)
        h[key]=l-np.log(len(a));h[key+'_ess']=1./(w@w);h[key+'_peak']=max(w)
        if key=='B':
            for label in ('amp','mp','K','scale','axis'):
                qstats(h,label,v[label][sel],w)
    return h
def field(tag,N,rep,nb,na,src,shape,lam,levels,masses,settings,rhos):
    seeds=zlib.crc32(f'G114_{tag}_{N}_{rep}_{nb}_{na}'.encode())
    u=qmc.Sobol(10,seed=seeds).random_base2(levels)
    assert len(u)==N
    arc=None if shape=='static'else empirical('a1',shape,float(lam))[0]
    d=Pair(rep,N=N,primary=arc,src=src)
    s,k=d.sky(.15)
    a=params(d.a,d.da,s['ma'],na);b=params(d.b,d.db,s['mb'],nb)
    factor=-b['beta']/a['beta']
    scale=(a['host']/b['host'])**(2./3.)*abs(factor)
    couplers=dict((r,Coupling(d,r))for r in rhos)
    err=max(c.test(d)for c in couplers.values())
    ind=draw(a,u[:,3:],s['pi'],'high')
    ai=vector(a,ind)
    zi,li=pointing(d.a,d.x+ai,d.da['j'],d.i)
    out=[]
    for mode in settings:
        for mass in masses:
            mp=np.full(N,mass)
            sb=event(b,u,s['pi'],mp,mode)
            ma=mp*scale
            aa=event(a,u,s['pi'],ma,mode,equiv=factor)
            common=(aa['guard']>=5.)&(sb['guard']>=5.)&(ma<=13.)
            independent=(ind['guard']>=5.)&(sb['guard']>=5.)
            y=vector(b,sb);x=vector(a,aa)
            check=verify(a,b,aa,sb)
            zb,lb=pointing(d.b,d.y+y,d.db['j'],d.j)
            za,la=pointing(d.a,d.x+x,d.da['j'],d.i)
            lab=dict(tag=tag,src=src,shape=shape,lam=lam,component=nb,primary=na,seed=seeds,
              mode=mode,period=P14,epoch=E14,e=MODES[mode],mass=mass,rep=rep,N=N,equal=check,state=d.err)
            for r,c in couplers.items():
                null=k+c.solve(d.za,d.zb)
                given=k+li-d.la+c.solve(zi,d.zb)
                ob=k+lb-d.lb+c.solve(d.za,zb)
                mirror=k+la-d.la+c.solve(za,d.zb)
                both=k+li-d.la+lb-d.lb+c.solve(zi,zb)
                if r==0.:assert max(abs(null+both-ob-given))<2.e-7
                if mode==settings[0]and mass==masses[0]:
                    for i in [0,5]:
                        test=direct(d.a,d.b,d.x[i]+ai[i],d.y[i]+y[i],d.da['j'][i],d.db['j'][i],r,d.i,d.j)
                        err=max(err,abs(test-(d.la[i]+d.lb[i]+both[i]-k[i])))
                    assert err<1.e-5
                for form,sel,scores in [('common',common,dict(null=null,B=ob,A=mirror)),
                    ('independent',independent,dict(null=null,B=ob,A=given,both=both))]:
                    vals=result(scores,sb,sel)
                    out.append(dict(**lab,rho=r,form=form,accepted=int(sum(sel)),direct=err,
                                    support=np.mean(sel),**vals))
    path=WIN/tag;path.mkdir(exist_ok=True)
    save(path/f'timing_{nb}_{na}_{rep}.csv',out,list(dict.fromkeys(k for r in out for k in r)))
    print(nb,na,rep,len(out),err,max(v['equal']for v in out),min(v['support']for v in out))
def main():
    tag,src,shape,lam,level,masses0,settings,rhos=sys.argv[1:9]
    # The stored image posteriors are finite. Use a common power of
    # two below the smallest pool. Do not fabricate independent states.
    level=min(int(level),13)
    grid=list(product([1,2],repeat=2))
    rep,j=divmod(int(os.getenv('SLURM_ARRAY_TASK_ID',0)),len(grid))
    field(tag,1<<level,rep,*grid[j],src,shape,float(lam),level,list(map(float,masses0.split(','))),
          settings.split(','),list(map(float,rhos.split(','))))
if __name__=='__main__':main()
