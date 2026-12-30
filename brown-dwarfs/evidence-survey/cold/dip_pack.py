"""Compact time streams for tests on the sector and event timescales."""
from dip_native import *
from ffi_pack import combine
def main():
    d={};e={};z=[]
    for v in rd(NAT/'sectors.csv'):
        s=int(v['sector']);m=v['source']
        tag=m+'_'+str(s)
        a=np.load(NAT/('data_'+tag+'.npz'))
        t=a['t'];dt=float(a['dt'])
        mask=np.zeros(len(t),bool)
        for lab,n,c,w,ig in events(s,t):mask|=abs(t-c)<1.1
        L=a['labels'].tolist()
        # Keep all native measurements in event cutouts. For control
        # windows average at most three 120-s or two 200-s samples.
        k=max(1,round(360./86400./dt))
        gap=np.flatnonzero(np.diff(t)>dt*1.12)+1
        start=np.concatenate([np.arange(a,b,k)for a,b in zip(np.r_[0,gap],np.r_[gap,len(t)])])
        count=np.diff(np.r_[start,len(t)])
        mean=lambda y:(np.add.reduceat(y,start,axis=0).T/count).T
        c=mean(t)
        assert max(abs(c-.5*(t[start]+t[start+count-1])))*86400.<.2
        assert len(t)==count.sum()and min(count)>0
        names=L+['Bstellar','Bfast','Bsingle','Braw']
        x=np.c_[a['motion'],a['stellar'][:,1],a['fast'][:,1],a['single'][:,1],a['base'][:,1]]
        alt=[i for i,l in enumerate(names)if l in ['A','B','C','D','H','dx','dy','sky','shear','scatter','pdc','sap','Bstellar','Bfast','Braw']]
        assert np.isfinite(x).all()
        for g,y,w,u,nm in [(d,mean(x[:,alt]),c,dt*count,[names[i]for i in alt]),(e,x[mask],t[mask],np.full(sum(mask),dt),names)]:
            g[tag+'_t']=w;g[tag+'_dt']=u.astype('f4');g[tag+'_lab']=np.array(nm);g[tag+'_y']=y.astype('f4')
        z.append(dict(sector=s,source=m,native=len(t),near=sum(mask),short=len(c),coadd=k,kept=min(count),dt=dt*86400.))
    save(NAT/'compressed.csv',z)
    for f,raw in [('all',d),('cut',e)]:
        path=NAT/f'series_{f}.npz';np.savez_compressed(path,**raw);print(path.name,path.stat().st_size)
if __name__=='__main__':main()

