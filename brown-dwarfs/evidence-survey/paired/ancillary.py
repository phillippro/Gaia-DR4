"""Extract two Hipparcos time series and audit reductions of stellar velocities.
Use the printed JD/BJD in each catalogue. Ground-based clock distinctions are
negligible on this grid. No RV data are used twice in a single experiment.
"""
from likelihood import *
import json,hashlib
raw=P.parents[4]/'dwarfs'
cat=raw/'astrometry/catalog/hip2.dat'
inp=raw/'data/combined'
frame=P.parents[1]/'multi-host/input/source/frame.json'
manifest=[]
def source(path):
    manifest.append(dict(name=path.name,nbytes=path.stat().st_size,sha256=hashlib.sha256(path.read_bytes()).hexdigest()))
    return path
def matrix(a,b):
    return np.array([[-np.sin(a),np.cos(a),0.],
                     [-np.sin(b)*np.cos(a),-np.sin(b)*np.sin(a),np.cos(b)],
                     [np.cos(b)*np.cos(a),np.cos(b)*np.sin(a),np.sin(b)]])
def hip():
    fr=json.loads(source(frame).read_text());keys={'hd89744':50786,'hd221356':116106}
    rows=[];history=[]
    with source(cat).open() as h:
        next(h);tbl={int(a[0]):a for a in map(str.split,h) if a and int(a[0]) in keys.values()}
    for key,n in keys.items():
        sid=SYSTEMS[key]['a_id'];g=GA[sid]
        x=tbl[n];assert int(x[1])==5
        a,b,pi,mu,mv=map(float,x[4:9]);ga,gb=np.deg2rad(qrow(g,'ra','dec'))
        T0=matrix(ga,gb);R=T0@matrix(a,b).T
        offset=(3.6e6*180/math.pi)*R[:2,2]/R[2,2]
        predicted=-26.25*np.array(qrow(g,'pmra','pmdec'))
        assert np.linalg.norm(offset-predicted)<12.
        f=source(inp/'hip2'/('H%03d'%(n//1000))/('HIP%06d.d'%n))
        scan=np.loadtxt(f,skiprows=1)
        assert int(f.read_text().split()[0])==n and len(scan)==int(x[14])
        good=scan[:,6]>0.
        orb,dt,pf,u,v,r,err=scan[good].T
        val=r+pf*pi+dt*(mu*u+mv*v)
        # Express each great-circle position on Gaia A's tangent plane.
        U,V=R[:2,:2]@np.array([u,v])
        val+=U*offset[0]+V*offset[1]
        B=np.array([T0[1],-T0[0]])
        def correction(group):
            d=fr[group];O=B@d['orientation_mas'];F=B@d['spin_masyr']
            return U*(O[0]+dt*F[0])+V*(O[1]+dt*F[1])+pf*d['plx_offset']
        group='bright' if float(g['phot_g_mean_mag'])<6 else 'mid'
        geom=correction(group);glob=correction('all')
        history.append(dict(key=key,hip=n,sid=sid,ra=a,dec=b,pi=pi,mu=mu,mv=mv,group=group,east=offset[0],north=offset[1],
                       n=len(scan),drop=(~good).sum(),n_keep=good.sum(),matched_mas=np.linalg.norm(offset-predicted)))
        for i,z in enumerate(val):
            rows.append(dict(key=key,hip=n,orbit=int(orb[i]),year=dt[i],t=(dt[i]-26.25)*Y,pf=pf[i],u=U[i],v=V[i],
                y=z-geom[i],global_y=z-glob[i],uncal=z,s=err[i],check=r[i]))
        print(history[-1])
    write(D/'hip.csv',rows);write(P/'hip_sources.csv',history)
def velocities():
    data={};over=[]
    def add(k,p,style=False):
        v=np.loadtxt(source(p),comments=('|','\\')) if style else np.loadtxt(source(p),skiprows=1)
        y=v[:,:3].copy()
        if k=='AFOE':y[:,0]+=2400000.
        assert (y[:,0]>2449000).all() and (y[:,2]>0).all()
        data[k]=y
    for a in ('AFOE','LICK6','LICK8','HRS','SMITH'):add(a,inp/'HD89744'/('HD89744_'+a+'.dat'))
    for i in range(1,5):
        k='00'+str(i);add(k,P/'hd89744'/('UID_0050786_RVC_'+k+'.tbl'),True)
    add("KECK",inp/'HD221356/HD221356_KECK.vels')
    for k,v in [('AFOE','001'),('HRS','003'),('SMITH','004'),('LICK6','001'),('002','003'),('003','002'),('LICK6','LICK8')]:
        l,r=data[k],data[v]
        d=np.abs(l[:,None,0]-r[:,0])
        z=r[d.argmin(axis=1)];m=d.min(axis=1)
        q=(z-l)[m<.01,1]
        row=dict(left=k,right=v,n1=len(l),n2=len(r),d0001=(m<.0001).sum(),d01=(m<.01).sum(),d10=(m<.10).sum(),
            dspan=max(q)-min(q) if len(q) else '',dsig=np.std(q) if len(q) else '',min_day=m.min())
        over.append(row)
        if k in ('AFOE','HRS','SMITH'):
            assert max(m)<1.e-6 and row['dspan']<1.e-3
    write(P/'rv_overlap.csv',over)
    vals=[]
    for k,a in data.items():
        if k in ['AFOE','HRS','SMITH']:continue
        for t,y,s in a:
            # The Keck detector upgrade is a zero-point change.
            g=('KECKpre' if t<2453225. else 'KECKpost') if k=='KECK' else k
            vals.append(dict(key='hd221356' if k=='KECK' else 'hd89744',instrument=g,jd=t,rv_ms=y,sigma_ms=s))
    write(D/'ground.csv',vals)
if __name__=='__main__':
    hip();velocities();write(P/'ancillary_sources.csv',manifest)

