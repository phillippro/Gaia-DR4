"""Cross-check earlier Hipparcos input selections with the official
signed-error Java export. Never treat two releases as independent data."""
from anchors_data import *
from scipy.optimize import linear_sum_assignment
S=HERE.parents[1]/'multi-host'/'input'
def inventory(zpath=None):
    rr=[]
    for f in ['source/ref.csv','source/additional_ref.csv','reference/206893_ref.csv','young/174429_ref.csv','young/hip_ref.csv']:
        rr.extend(r for r in read(S/f) if r['hd']!='pztel')
    assert len(rr)==19==len(set(r['hd'] for r in rr))
    k,x,y=np.loadtxt(cat,skiprows=1,usecols=(0,4,5)).T
    for r in rr:
        u,v=np.deg2rad(ll.qrow(r,'ra','dec'))
        d=np.hypot((u-x)*np.cos(v),v-y)*206264806.247
        j=d.argmin();hip=int(k[j]);r.update(hip=hip,sep=float(d[j]))
        assert d[j]<100
    if zpath:
        assert sha(zpath) in (X/'hip'/'source.txt').read_text()
        with zipfile.ZipFile(zpath) as z:
            for hip in [t['hip'] for t in rr]+[50786,116106]:
                name='H%06d.d'%hip
                payload=z.read('ResRec_JavaTool_2014/H%03d/%s'%(hip//1000,name))
                dst=X/'hip'/name
                if dst.is_file():assert dst.read_bytes()==payload
                else:dst.write_bytes(payload)
    return rr
def assess(rr):
    out=[];matches=[]
    for r in rr:
        h=r['hip'];key=r['hd']
        parent=S/'source'/(key+'_hip.csv')
        pri=read(parent)
        q=np.array([ll.qrow(t,'t','pf','s','c','y','sig') for t in pri])
        java=X/'hip'/('H%06d.d'%h);lines=java.read_text().splitlines()
        head=lines[6].split()[1:];other=lines[8].split()[1:]
        x=np.loadtxt(java)
        n,nb=int(head[2]),int(other[3]);nr=int(other[4])
        assert int(head[0])==h
        good=x[:,6]>0
        # Intra-orbit ties need not occur in the same order.
        diff=(q[:,None,:4]-x[None,:,1:5])
        dist=np.sqrt(np.sum((diff/np.array([.0006,.0006,.00012,.00012]))**2,axis=2))
        a,b=linear_sum_assignment(dist)
        bad=(~good[b])&(dist[a,b]<3.)
        match=(dist[a,b]<1.e-6)
        e=np.asarray(lines[10].lstrip('#').split()[:5],float)
        y=x[:,5]+x[:,2]*e[2]+x[:,1]*(e[3]*x[:,3]+e[4]*x[:,4])
        for i,j in zip(a,b):
            matches.append(dict(key=key,hip=h,index=i,java_index=j,orbit=int(x[j,0]),year=q[i,0],epoch=x[j,1],time_error=q[i,0]-x[j,1],
                                sig=q[i,5],s_java=x[j,6],dist=dist[i,j],source_row=i,flag=int(not good[j]),
                                delta_position=q[i,4]-y[j]))
        out.append(dict(**r,status=int(head[4]),n_prior=len(q),n_records=n,n_obs=nb,rejected=nr,n_accepted=sum(good),
             signs=(~good).sum(),aligned=sum(dist[a,b]<3.),exact=sum(match),bad_aligned=sum(bad),
             max_dist=dist[a,b].max(),max_delta=max(abs(q[a,4]-y[b])),eq=normal(x[good]) if int(head[4])==5 else '',
             sha_java=sha(java),sha_old=sha(parent)))
        print(key,h,head[4],len(q),n,nb,nr,sum(good),sum(bad),sum(match),round(dist[a,b].max(),3),flush=True)
    write(X/'hip_previous.csv',out);write(X/'hip_previous_obs.csv',matches)
def control():
    import anchors_data as raw
    prev=raw.KEYS,raw.I,raw.X,raw.a.CATA
    dest=X/'control';dest.mkdir(exist_ok=True)
    try:
        raw.KEYS={'hd89744':50786,'hd221356':116106}
        raw.X=raw.I=dest
        (dest/'hip').mkdir(exist_ok=True)
        for n in raw.KEYS.values():
            t='H%06d.d'%n
            (dest/'hip'/t).write_bytes((X/'hip'/t).read_bytes())
        raw.a.CATA=ll.GA
        raw.hipparcos()
        (I/'hip_control.csv').write_bytes((dest/'hip.csv').read_bytes())
    finally:raw.KEYS,raw.I,raw.X,raw.a.CATA=prev
if __name__=='__main__':
    assess(inventory(Path(sys.argv[1]) if len(sys.argv)>1 else None))
    control()
