"""Combine independent evidences on a common scale. No pooling of reductions.
Test the complete optical posterior against held-out WISE positions.
"""
from wide import *
import model,fit,infer
from scipy.special import logsumexp
from datetime import date,timedelta
import wise_data
from functools import lru_cache
def get(n,tag,j):
    al=n=='al189'
    obj=model.Model(tag,j) if al else Model(n,tag,j)
    root=fit.ROOT if al else infer.ROOT
    pats=['fit_%s_%d_*.npz'%(tag,j)] if al else ['%s_%s_%d_*.npz'%(n,tag,j)]
    files=sorted(root.glob(pats[0]))
    if not files:return
    w=[];z=[];rows=[];reps=[]
    for f in files:
        r=int(f.stem.split('_')[-1])
        with np.load(f) as a:
            w.append(a['w']);z.append(float(a['logz']))
            xx=a['x'];yy=a['out']
            # Cross-check orbit, mass, flux scale and likelihood convention.
            for i in range(3):
                u=len(xx)*(i+1)//4
                ld,features=obj.result(xx[u])
                assert np.max(abs(features-yy[u]))<1.e-6 and abs(a['ll'][u]-ld)<1.e-6
            rows.append((fit.parameters if al else infer.params)(obj,xx,yy))
            reps.append(np.full(len(xx),r))
    wt0=np.exp(z-logsumexp(z))
    weight=np.concatenate([wi*zi for wi,zi in zip(w,wt0)])
    assert abs(weight.sum()-1)<1e-7
    q={k:np.concatenate([r[k] for r in rows]) for k in rows[0].keys()}
    return obj,weight,q,np.concatenate(reps),dict(pair=n,tag=tag,model=j,name=MODELS[j],reps=len(files),logz=logsumexp(z)-np.log(len(z)),
              ess=1./(weight@weight),max_rep=wt0.max(),span=np.ptp(z))
def quant(v,w,wd=''):
    return {wd+k:x for k,x in zip('05 16 50 84 95'.split(),fit.qtile(v,w))}
def extended(p):
    for k in ['B','A']:
        if 'P'+k not in p:continue
        q=p['q'+k];M=p['M'+k];P=p['P'+k]
        a=(M*(1+q)*(P/YEAR)**2)**(1/3)
        p.update({'inc'+k:np.degrees(np.arccos(p['cosi'+k])),'aAU'+k:a,'amas'+k:a*p['pi'],
                  'periAU'+k:a*(1-p['e'+k]),'massTot'+k:MJ*M*(1.+q),
                  'fsep'+k:(1+1/q)*p['K'+k]})
        if k=='B' and 'etaG' in p:
            for l in ['G','K']:
                p['delta'+l]=-2.5*p['eta'+l]*np.log10(q)
def track(p,t,k,idx):
    a=[p[name+k][idx,None] for name in ('P','e','phi','cosi','Omega','omega','M','q')]
    P,e,f,c,h,w,M,q=a
    mean=(f+TAU*t[None,:]/P)%TAU
    E=mean+.85*e*np.sign(np.sin(mean))
    for i in range(13):
        d=(E-e*np.sin(E)-mean)/(1.-e*np.cos(E));E-=d
        if abs(d).max()<1.e-12:break
    assert abs(E-e*np.sin(E)-mean).max()<1e-10
    b=np.sqrt(1-e*e)
    x=np.cos(E);y=np.sin(E);u=np.cos(w);v=np.sin(w)
    X=u*(x-e)-v*b*y;Y=c*(v*(x-e)+u*b*y)
    fx=np.cos(h)*X-np.sin(h)*Y;fy=np.sin(h)*X+np.cos(h)*Y
    z=KV*TAU/P*np.sqrt(1-c*c)*(-v*y+u*b*x)/(1-e*x)
    return fx,fy,z
def forecast(p,w,rep,info):
    # Coordinates are companion minus Ba. The velocities are Ba relative to
    # its own binary barycentre. Astrometry leaves a +/- node ambiguity.
    origin=date(2000,1,1)
    calendar=[date(2027,1,1)+timedelta(days=7*j) for j in range(105)]
    t=np.array([(a-origin).days+2451544.5-JD for a in calendar])
    r=[];s=[]
    for b in range(0,len(t),8):
        x,y,speed=track(p,t[b:b+8],'B',np.arange(len(w)))
        for j in range(x.shape[1]):
            east=-p['amasB']*x[:,j];north=-p['amasB']*y[:,j]
            rho=np.hypot(east,north);ang=np.arctan2(east,north)
            rv=p['alphaB']/p['pi']*speed[:,j]
            if b+j==0:rv0=rv
            rel=abs(rv)*(1.+1./p['qB'])
            arg=w@np.exp(1j*ang)
            center=np.angle(arg);delta=np.angle(np.exp(1j*(ang-center)))
            d=dict(**info,date=str(calendar[b+j]),prob10=w@(rho>10.),prob15=w@(rho>15.),prob20=w@(rho>20.),
                 prob3=w@(rel>3.),prob5=w@(rel>5.),meanPA=np.rad2deg(center)%360.,resultant=abs(arg))
            for name,v in [('sep',rho),('east',east),('north',north),('absRV',abs(rv)),
                           ('relRV',rel),('deltaRV',abs(rv-rv0)),('dPA',np.degrees(delta))]:
                d.update(quant(v,w,name))
            r.append(d)
    # All pairs of monthly epochs. Weight using the sign-invariant change in
    # velocity, preserving the *same* orbital node on the two nights.
    ind=np.arange(0,len(t),4)
    resid=np.empty((len(w),len(ind)))
    for i in range(0,len(ind),7):
        _,_,c=track(p,t[ind[i:i+7]],'B',np.arange(len(w)))
        resid[:,i:i+c.shape[1]]=c*(p['alphaB']/p['pi'])[:,None]
    for a,i in enumerate(ind):
        for b,j in enumerate(ind[:a]):
            diff=abs(resid[:,a]-resid[:,b])
            s.append(dict(**info,first=str(calendar[j]),last=str(calendar[i]),days=int(t[i]-t[j]),
                 prob1=w@(diff>1.),prob2=w@(diff>2.),prob3=w@(diff>3.),prob5=w@(diff>5.),**quant(diff,w,'dRV')))
    return r,s
@lru_cache(None)
def external(n):return wise_data.prepared(n)
def checkwise(p,w,rep,info):
    n=info['pair'];d,f,H=external(n)
    rows=[];kept=np.flatnonzero(w>1.e-13);assert w[kept].sum()>1-2.e-7
    g={k:[] for k in H}
    for m in range(0,len(kept),350):
        ids=kept[m:m+350];offset=np.zeros((len(ids),len(d),2))
        for k,h in enumerate('AB'):
            if 'P'+h not in p:continue
            u,v,_=track(p,d[:,k],h,ids)
            amp=(p['lightK'] if k else -p['alphaA'])/p['pi']
            offset+=np.stack([u,v],axis=-1)*amp[ids,None,None]
        sm=offset.reshape(len(ids),-1)@f.T
        for key,(proj,y,nu) in H.items():
            q=sm@proj.T
            # Conditional parallax is Gaussian. Integrate its residual uncertainty.
            m1=p['pi'][ids];v1=p['spi'][ids]**2
            c=q@y;F=np.sum(q*q,axis=1)
            ln=m1*c-.5*m1*m1*F+.5*v1*(c-m1*F)**2/(1.+v1*F)-.5*np.log1p(v1*F)
            g[key].append(np.column_stack([ln,m1*np.sqrt(F)]))
    v=w[kept]/w[kept].sum();r=rep[kept]
    for key,val in g.items():
        (floor,parity,free)=key;_,y,nu=H[key]
        vals=np.vstack(val);l=vals[:,0]
        ll=np.log(v)+l
        ln=logsumexp(ll);w2=np.exp(ll-ln)
        changes=[logsumexp(ll[r==i])-np.log(v[r==i].sum()) for i in np.unique(r)]
        rows.append(dict(**info,frames=len(d),nepoch=len(y)//2,floor=floor,parity=int(parity),
            free_pi=int(free),dof=nu,chi0=y@y,ln_update=ln,BF_update=np.exp(ln),low=min(changes),high=max(changes),
            updated_ess=1./(w2@w2),max_weight=np.max(w2),**quant(l,v,'ln'),**quant(vals[:,1],v,'snr')))
    return rows
def posterior(q,w,info):
    a=[]
    for name,val in q.items():
        if not np.any(val):continue
        a.append(dict(**info,quantity=name,**quant(val,w,'q')))
    return a
def run(n,tag):
    p=[];b=[];l=[];h=[]
    for j in range(8):
        out=get(n,tag,j)
        if out is None:continue
        obj,w,q,rep,info=out
        print(info,flush=True);extended(q)
        p.extend(posterior(q,w,info))
        if n in ('k1','al189') and (tag.endswith('8k') or tag in ('broad','base','full','gaia','bright','light','red','brightgaia','peaks','young','two','decay','plus','wide','strict')) and j in (1,2,3,4,5,7):
            b.extend(checkwise(q,w,rep,info))
        if n=='al189' and j==4 and tag in ('base','bright','red','gaia','strict','plus','two','decay'):
            l,h=forecast(q,w,rep,info)
    assert p
    for data,label in [(p,'post'),(b,'wise'),(l,'future'),(h,'pairs')]:
        if data:save(W/('view_%s_%s_%s.csv'%(label,n,tag)),data)
if __name__=='__main__':
    n,t=sys.argv[1:3];i=int(sys.argv[3])
    names=n.split(',');tags=t.split(',')
    run(names[i//len(tags)],tags[i%len(tags)])
