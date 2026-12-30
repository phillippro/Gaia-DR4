"""Compare stationary sky structure, common motion and independent halves.

All image intensities in a visit enter once. Allow the empirical detector
profile and its derivative corrections to be calibrated afresh in each
half. The held-out score conditions on the sky distribution in the
opposite half, not the globally fitted position.
"""
from window_shape import *
def factors(obj):
    q=obj.q
    look={int(v['transit_id']):float(v['pf'])for v in vf.rd(HERE/'input/w27.csv')if v['mode']=='standard'and v['body']=='B'}
    pf=np.array([look[i]for i in q.visit])[q.i]
    t=q.t/Y/(1.-vf.LB)
    # Apparent relative velocity including the change in parallax.
    out={'common':np.zeros(len(q.i))}
    for k,e,n,p in [('background',56.58152,96.22583,-21.33231),('primary',3.78635,-2.18197,.57838)]:
        out[k]=((e*q.u+n*q.v)*t+p*pf)/q.width
    return out
def gram(obj,xy,delta):
    q=obj.q
    h=[];x=[];err=0.
    for i in range(0,len(xy),60):
        v=xy[i:i+60]
        d=(v[:,0,None]*q.u+v[:,1,None]*q.v)/q.width+delta[None,:]
        V=shape(q.x[None,:,:]-d[:,:,None],obj.w,obj.b)[0]
        z=obj.remove(np.einsum('bjk,jkm->bjm',V,obj.Z).reshape(len(v),-1))
        h.extend(np.sum(z*z,1));x.extend(z@obj.y)
        if not i:
            y=obj.y
            f=.017
            err=max(abs(f*(z[0]@y)-.5*(f*f)*(z[0]@z[0])-.5*(y@y-(y-f*z[0])@(y-f*z[0]))),
                np.max(abs(z[0]@obj.N),initial=0.))
    assert err<1.e-6
    return np.array(h),np.array(x),err
def cells(H,x,n):
    a,b=roots_legendre(n)
    v=.001*np.exp(.5*(a+1.)*np.log(200.))
    L=v*x[:,None]-.5*v*v*H[:,None]+np.log(.5*b)
    return logsumexp(L,axis=1),logsumexp(L+np.log(v),axis=1)
def solve(tag,kinds,pair,n,m):
    # Half-cell sequence for log radius and position angle.
    d=np.repeat(36.*(390./36.)**((np.arange(n)+.5)/n),m)
    g=np.tile((np.arange(m)+.5)*T/m,n)
    xy=np.column_stack((d*np.sin(g),d*np.cos(g)))
    units=[]
    for cut in pair.split('-'):
        name=kinds+('_'+cut if cut!='full'else '')
        a=Differential('w27',name)
        data=factors(a)
        print(name,a.rec['n'],a.rec['reduced'],flush=True)
        unit={};units.append(unit)
        for law in data:
            H,x,err=gram(a,xy,data[law])
            unit[law]=(H,x,err,a.rec['n'],a.scale)
    rows=[]
    tests=['common','background','primary']
    for law in tests:
        for scale in ('pixels','fitted'):
            seq=[]
            for idx,k in enumerate(units):
                h,v,e,num,b=k[law]
                S=b if scale=='fitted'else 1.
                seq.append((h/S,v/S,num))
            use=['full']if len(seq)==1 else pair.split('-')+['joined']
            if len(seq)==2:seq.append(tuple(a+b for a,b in zip(*seq)))
            for prior,ok in [('full',np.ones(len(d),bool)),('edges',d>250.),('middle',(d>=125.)&(d<250.))]:
                results=[]
                for name,(h,v,num) in zip(use,seq):
                    H,x=h[ok],v[ok];p=xy[ok]
                    L,Q=cells(H,x,148);C,_=cells(H,x,96)
                    value=logav(L);qa=abs(value-logav(C))
                    assert qa<.003,qa
                    i=np.argmax(L);post=vf.norm(L)
                    z=dict(model=kinds,split=pair,law=law,scale=scale,range=prior,subset=name,
                           visits=num,steps=n,angles=m,n=sum(ok),ln=value,logpeak=L[i],f=x[i]/H[i],se=H[i]**-.5,
                           EF=np.exp(logav(Q)-value),E=p[i,0],N=p[i,1],sep=d[ok][i],pa=np.degrees(g[ok][i]),spatial_ess=1./(post@post),
                           within_pixel=post[np.linalg.norm(p-p[i],axis=1)<58.95].sum(),
                           within_200=post[np.linalg.norm(p-[-120.,-168.],axis=1)<58.95].sum(),
                           within_330=post[np.linalg.norm(p-[199.,-265.],axis=1)<58.95].sum(),
                           beyond=post[d[ok]>350.].sum(),verify=e,rule=qa)
                    results.append(z)
                if len(seq)>1:
                    s,t,mix=results
                    s['prediction']=mix['ln']-t['ln']
                    t['prediction']=mix['ln']-s['ln']
                    mix['coherence']=mix['ln']-s['ln']-t['ln']
                    mix['between']=np.hypot(s['E']-t['E'],s['N']-t['N'])
                rows.extend(results)
    path=WIN/tag;path.mkdir(exist_ok=True)
    vf.save(path/f'profiles_{kinds}_{pair}.csv',rows,list(dict.fromkeys(k for r in rows for k in r)))
    print(len(rows),[(r['law'],r['subset'],round(r['ln'],4))for r in rows if r['scale']=='pixels'and r['range']=='full'],flush=True)
if __name__=='__main__':
    tag,models,parts,n,m=sys.argv[1:6]
    a=models.split(',');b=parts.split(',')
    i,j=divmod(int(os.getenv('SLURM_ARRAY_TASK_ID',0)),len(b))
    solve(tag,a[i],b[j],int(n),int(m))
