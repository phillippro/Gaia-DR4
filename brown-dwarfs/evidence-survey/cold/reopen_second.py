"""Check the top all-sector clock on other products and extractions.

Measurements from different TESS products are correlated. Every
amplitude uses the selected period, epoch and width without a new
optimization. Keep gaps in the event count even when no fit is made.
"""
from reopen_test import *
from dip_test import read,extract
def selected():
    v=rd(U/'reBlind/peaks_w33_every_B_main_all_1.csv')[0]
    assert v['sign']=='1'and v['rank']=='1'
    return tuple(float(v[k])for k in ('P','epoch','duration'))
def coverage(s,a,p,e,w):
    dt=a.dt
    t=a.t
    out=[]
    for j in range(int(np.floor((t[0]-e)/p)),int(np.ceil((t[-1]-e)/p))+1):
        ts=e+p*j
        if not t[0]<ts<t[-1]:continue
        u=t-ts
        a0=response(u,dt,w,0.)
        it=a0>0.
        out.append(dict(sector=s,period=p,epoch=e,width=w,cycle=j,centre=ts,total=sum(it),
                    coverage=np.sum(a0*dt)/w,nearest=min(abs(u))*24.,head=sum(u<0),tail=sum(u>0.),
                    distance14=abs((ts-E14+P14/2.)%P14-P14/2.)*24.))
    return out
def archive(tag,i):
    s,src=([ (v,'FFI') for v in SECT]+[(v,'TP')for v in SECT if v not in (48,49)])[i]
    a=read(s,src,'all')
    p,e,w=selected()
    windows=coverage(s,a,p,e,w)
    points=[]
    for b,k,name in [(.52,1,'line'),(.64,2,'curve')]:
        t=np.arange(a.t[0],a.t[-1],1./48.)
        keep=np.ones(len(t),bool)
        for period,epoch in [(P14,E14),(p,e),trial()['tce'][:2]]:
            keep&=abs((t-epoch+period/2.)%period-period/2.)>b+.12
        controls=[extract(a,v,w,0.,b,k)for v in t[keep]]
        clean=[r for r in controls if r is not None and r.clean]
        assert len(clean)>30
        Z=np.array([r.loss*np.sqrt(r.support)for r in clean])
        med=np.median(Z,axis=0);scale=np.sqrt(np.mean((Z-med[None])**2,axis=0))
        assert np.min(scale)>0.
        for r in windows:
            r['source']=src
            v=extract(a,r['centre'],w,0.,b,k)
            if v is None:
                r['retain_'+name]=0;continue
            r['retain_'+name]=int(v.clean)
            assert abs(v.rate-r['coverage'])<1.e-5
            amp=(v.loss-med/np.sqrt(v.support))
            err=np.maximum(v.scale,scale/np.sqrt(v.support))
            assert max(abs(amp))<1.e6 and v.norm<1.e-6
            for j,site in enumerate(a.labels):
                points.append(dict(sector=s,source=src,cycle=r['cycle'],site=site,baseline=name,time=r['centre'],before=v.pre*b*24.,
                    after=v.post*b*24.,used=v.rate,strict=int(v.clean),effective=v.support,frames=v.ind,controls=len(clean),
                    raw=v.loss[j],offset=med[j]/np.sqrt(v.support),loss=amp[j],error=err[j],white=v.scale[j],
                    control=scale[j]/np.sqrt(v.support),z=amp[j]/err[j],tail=np.mean(Z[:,j]>=v.loss[j]*np.sqrt(v.support)),
                    check=v.norm))
    root=R/tag;root.mkdir(exist_ok=True)
    save(root/f'visits_{i}.csv',windows)
    if points:save(root/f'product_{i}.csv',points)
    print(i,s,src,len(windows),len(points))
def external_test():
    dat=rd(P/'input/epoch_flux.csv');a=[];d=[];b=[]
    p,e,w=selected()
    for site in 'ABCD':
        for o in external(site,dat):
            z,h=measure(o,'fixed',p,e,w,0.,'allsky',site)
            a.append(z)
            if z['band']!='all':d+=h
            if site in 'AB'and z['band']in ('g','zi','all'):
                for a0 in np.arange(-1.5,1.51,.25):
                    for a1 in np.arange(-1.5,1.51,.25):
                        for dur in [w,2./24.]:
                            x,_=measure(o,'grid',p+(a1-a0)/(181*24.),e+a0/24.,dur,0.,'allsky',site)
                            x.update(first_h=a0,last_h=a1)
                            b.append(x)
    assert len(b)==2*3*13*13*2
    write('other_external',a);write('other_visits',d);write('other_timing',b)
    windows=[]
    for s in SECT:
        v=get(s)
        for h in coverage(s,v,p,e,w):
            y=response(v.t-h['centre'],v.dt,w,0.)
            assert h['total']==sum(y>0.)
            b0=y>0.
            h.update(previous=sum(b0&v.o),fraction=v.o@y/max(1.e-12,y.sum()),
              background=np.median(v.mon[b0,1])if any(b0)else '',left=v.dt*sum((v.t>h['centre']-.52)&(v.t<h['centre']-.1))*24.,
              right=v.dt*sum((v.t<h['centre']+.52)&(v.t>h['centre']+.1))*24.)
            windows.append(h)
    write('other_windows',windows)
if __name__=='__main__':
    tag=sys.argv[1];i=int(os.getenv('SLURM_ARRAY_TASK_ID',0))
    if tag=='external':external_test()
    elif i<36:go(tag,i,selected())
    else:archive(tag,i-36)
