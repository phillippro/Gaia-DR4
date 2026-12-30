"""Score the 2026 CD−35 2722 B position pair and/or velocities after release.

For positions supply date,east_mas,north_mas,sigma_e_mas,sigma_n_mas,rho.
Use one row for 2026-09-22 and one for 2026-11-10 on the same reference
system. Include non-common uncertainty. A constant camera zero point drops
out. --floor-mas is independent per date and per coordinate in mas.
For velocities supply day,rv_m_s,sigma_m_s,group, with a group for each
independent zero point. The inputs must use one extraction per spectrum.
"""
from score_correlated import *
import hashlib
def paired(v,B,reps=(0,1,2,3)):
    pack=bundles(v,B,reps)
    arrays={k:[] for k in ['sky','star','moon']}
    times=np.array([float(r['bjd']) for r in read(D/'future_release.csv')])
    for r in reps:
        file=D/('continuation_future_%s_%d.npz'%(v,r))
        with np.load(D/('sky_future_%s_%d.npz'%(v,r))) as a:
            if hashlib.sha256(file.read_bytes()).hexdigest()!=str(a['source']):raise ValueError('Unmatched forecast bank')
            np.testing.assert_array_equal(a['t'],times)
            for k in arrays:arrays[k].append(a[k+str(B)])
    for k in arrays:
        a=np.concatenate(arrays[k])
        if a.shape!=(len(pack['lw']),2,2) or not np.isfinite(a).all():raise ValueError('Invalid sky array')
        pack[k]=a
    pack['diff']=np.diff(pack['sky'],axis=1)[:,0]
    return pack
def positions(raw,floor=0.):
    r=sorted(raw,key=lambda v:v['date'])
    dates0=[u['date'][:10] for u in read(D/'future_release.csv')]
    if [t['date'] for t in r]!=dates0:raise ValueError('Expected one measurement each for '+', '.join(dates0))
    if not (np.isfinite(floor) and floor>=0.):raise ValueError('Use a nonnegative finite position floor')
    xy=[];C=2.*floor**2*np.eye(2)
    for t in r:
        e,n,a,b,rho=[float(t[x]) for x in ('east_mas','north_mas','sigma_e_mas','sigma_n_mas','rho')]
        if not np.isfinite([e,n,a,b,rho]).all() or a<=0. or b<=0. or abs(rho)>=1.:
            raise ValueError('Invalid sky measurement or covariance')
        xy.append([e,n]);C+=np.array([[a*a,rho*a*b],[rho*a*b,b*b]])
    return np.subtract(xy[1],xy[0]),C
def design_velocity(rv):
    ix,y,s,g=design(rv)
    h=contrasts(ix,g);z=np.zeros(6);v=np.zeros(6)
    z[ix]=y;v[ix]=s*s
    return h@z,h,v
def model_blocks(pack,r,p):
    out={}
    if r is not None:
        y,h,v=r
        out['RV']=y,observed(pack,h,v)
    if p is not None:
        d,C=p
        shape=(len(pack['lw']),2,2)
        out['sky']=d,(pack['diff'],np.broadcast_to(C,shape),pack['lw'])
    if r is not None and p is not None:
        a,M,w=out['RV'][1]
        n=len(y)
        V=np.zeros((len(w),n+2,n+2))
        V[:,:n,:n]=M;V[:,n:,n:]=C
        # The same draw indexes both channels. Only the additional noise is
        # independent conditional on that draw.
        out['joint']=np.r_[y,d],(np.c_[a,pack['diff']],V,w)
    return out
def evaluate_joint(v,r,p):
    if p is None and r is None:raise ValueError('No measurements')
    runs={};zs=[]
    for rep in [(0,),(1,),(2,),(3,),(0,1,2,3)]:
        d={}
        for B in (0,1):
            pack=paired(v,B,rep)
            if len(rep)==4:zs.append(pack['Z'])
            for k,(vec,model) in model_blocks(pack,r,p).items():
                d[k,B]=score(vec,model)[0]
        for k in ('RV','sky','joint'):
            if (k,0) not in d:continue
            l,s,w=d[k,0];u,t,q=d[k,1]
            runs.setdefault(k,[]).append((u-l,s,t,w,q))
    result=[]
    for k,rows in runs.items():
        z,a,b,w,x=rows[-1]
        lo,hi=np.min(rows[:4],axis=0)[0],np.max(rows[:4],axis=0)[0]
        result.append(dict(training=v,channels=k,ln_before=zs[1]-zs[0],ln_change=z,ln_after=zs[1]-zs[0]+z,
            repeat_lo=lo,repeat_hi=hi,eff0=a,effB=b,peak0=w,peakB=x,
            low_support=int(min(a,b)<100 or max(w,x)>.05 or hi-lo>.7)))
    return result
def check_case(v):
    rng=np.random.default_rng(62917)
    rv=[dict(day=day,rv_m_s=100*rng.normal(),sigma_m_s=40.+i,group='set'+str(i//3)) for i,day in enumerate(dates())]
    t=paired(v,1,(0,))['sky'].mean(axis=0)
    sky=[dict(date=r['date'][:10],east_mas=e,north_mas=n,sigma_e_mas=.1,sigma_n_mas=.18,rho=-.4)
        for r,(e,n) in zip(read(D/'future_release.csv'),t)]
    a=design_velocity(rv);b=positions(sky,.08)
    d=design_velocity([dict(r,rv_m_s=r['rv_m_s']+13.*(1+i//3)) for i,r in enumerate(rv)])
    f=positions([dict(r,east_mas=r['east_mas']-5,north_mas=r['north_mas']+2.) for r in sky[::-1]],.08)
    for u,q in zip((*a,*b),(*d,*f)):np.testing.assert_allclose(u,q,atol=1.e-10)
    out=evaluate_joint(v,a,b)
    for B in (0,1):
        pack=paired(v,B,(0,))
        blocks=model_blocks(pack,a,b)
        logs=[]
        for k in ('RV','sky','joint'):
            val,(mu,c,w)=blocks[k]
            y=val-mu
            logs.append(-.5*(np.linalg.slogdet(c)[1]+(y*np.linalg.solve(c,y[:,:,None])[:,:,0]).sum(1)+len(val)*np.log(2*np.pi)))
        np.testing.assert_allclose(logs[2],logs[0]+logs[1],atol=2.e-9)
        z=score(*blocks['joint'])[0,0]
        np.testing.assert_allclose(z,logsumexp(logs[0]+logs[1]+pack['lw']),atol=1.e-9)
    print(v,'calibration invariance and independent joint score verified')
if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--positions',type=Path);parser.add_argument('--rv',type=Path)
    parser.add_argument('--datasets',nargs='+',default=['pub','seg90'],choices=['pub','seg90','segBT','raw','rawseg90','rawsegBT','union90','unionBT','rawunion90','rawunionBT','rawsegSpline','rawunionSpline'])
    parser.add_argument('--floor-mas',type=float,default=0.)
    parser.add_argument('--check',action='store_true')
    opt=parser.parse_args()
    if opt.check:
        for v in opt.datasets:check_case(v)
    else:
        if opt.positions is None and opt.rv is None:parser.error('Provide --positions or --rv or both')
        sky=positions(read(opt.positions),opt.floor_mas) if opt.positions else None
        vel=design_velocity(read(opt.rv)) if opt.rv else None
        rows=[r for v in opt.datasets for r in evaluate_joint(v,vel,sky)]
        w=csv.DictWriter(sys.stdout,list(rows[0]));w.writeheader();w.writerows(rows)
        if any(r['low_support'] for r in rows):
            print('Insufficient posterior support or inconsistent repeats. Refit all orbits before interpreting these scores.',file=sys.stderr)

