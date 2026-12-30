"""Let the data constrain the scale of seasonal biases and the chance of one bad observation.
Includes all same-data null fits and retains the normalizing factors.
"""
from robust import *
from omissions import modified
def specs():
    return [('206893',j,'base','usual',0.) for j in range(5)]+[
        ('206893',2,'fixed277','usual',0.),('206893',2,'segment_470_540','usual',0.),
        ('206893',3,'segment_470_540','usual',0.)]+[
        ('206893',j,'base','order6',0.) for j in range(4)]+[
        (k,j,'base','usual',0.) for k in ('190406','72946') for j in range(4)]+[
        ('4747',j,'base','usual',.4 if j else 0.) for j in range(4)]
def setup1(k,tag):
    d=modified(k,'all6',[]) if tag=='order6' else config(k)
    d.update(era=True,free_era=True)
    return d
def sample1(i):
    rep,t=divmod(i,len(specs()));k,j,p,tag,hill=specs()[t]
    run(k,j,1181440+i,[640,750,1030][rep],['rwalk','rslice','rwalk'][rep],[1.,.92,1.04][rep],p,None,
        'scale%02d'%t,.046,80+10*rep,data=setup1(k,tag),hill=hill)
def odds(X,m,h,lw,Z,tag,idx,method,extra=None):
    end=m.nw+7*len(h);n=len(X)
    # extra stores conditional allocation probabilities when interactions are used.
    if extra is None:
        extra=np.zeros((n,3))
        y0=m.d['ti'][m.isgr]
        for a in np.flatnonzero(probability(lw)>1.e-14):
            x=X[a];y=m.predict(x[:end],h)[0]
            extra[a]=allocation(m,y,x[end:],y0)
    p=np.exp(X[:,m.nw+7*h.index('B')]) if 'B' in h else None
    rows=[]
    for mix in [0.,.10,.50,1.]:
        k=m.k
        w0=probability(lw)
        w=w0*2.*((1.-mix)*extra[:,0]+mix*(1.-extra[:,0]))
        total=w.sum();w/=total
        r=dict(hd=k,model=HOSTS.index(h),tag=tag,slot=idx,preset=specs()[idx][2],hill=specs()[idx][4],
               method=method,prob_one=mix,logz=Z+np.log(total),ess=ess(w),
               p_one=w0@(2.*mix*(1.-extra[:,0]))/total,largest=max(w))
        for name,x in [('year',X[:,end+4]),('G',X[:,end])]:
            for label,z in zip(['16','50','84'],quant(x,w,[.16,.5,.84])):r[name+label]=z
        if k=='206893':r.update(p_2023=w0@(2.*mix*extra[:,1])/total,weighted_2023_sigma=w0@(2.*mix*extra[:,2])/total)
        if p is not None:
            peak=(p>=470)&(p<=540)
            r.update(peak=w@peak,near277=w@(abs(p/277.59-1)<.05),median=quant(p,w,.5))
            if k=='206893':r['peak_2023']=w0@(2.*mix*extra[:,1]*peak)/total
        rows.append(r)
    return rows
def allocation(m,y,s,y0):
    c,d=change(m,y,s);pi=np.exp(d-np.log(2.*d.size)-c)
    a0=.5*np.exp(-c)
    assert abs(a0+pi.sum()-1.)<1.e-7
    return [a0,pi[y0==60127.218].sum(),np.sum(pi[y0==60127.218]*scales)]
def tabulate():
    rows=[]
    for i,(k,j,p,tag,hill) in enumerate(specs()):
        m=Model(k,data=setup1(k,tag));h=HOSTS[j]
        X,M,w,z,Z,E=load(k,j,['scale%02d'%i],2)
        rs=odds(X,m,h,np.log(w),z,tag,i,'kepler')
        for r in rs:
            r.update(spread=np.ptp(Z),runs=len(Z),z1=Z[0],z2=Z[1],z3=Z[2] if len(Z)>2 else '')
        rows+=rs
        print(i,rows[-2],flush=True)
    write('hierarchy',rows)
if __name__=='__main__':
    if sys.argv[1]=='verify':checks(True)
    elif sys.argv[1]=='summary':tabulate()
    else:sample1(int(sys.argv[1]))

