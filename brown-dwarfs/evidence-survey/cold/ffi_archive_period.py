"""Aperture controls from QLP and SPOC on the two bright TESS targets."""
from ffi_harmonic import *
from ffi_series import process
from types import SimpleNamespace
import ffi_harmonic as harmonic
def read_ap(k,source,site):
    out=[]
    j=int(site=='raw')
    with np.load(B/'archive.npz')as z:
        stamp=f'{k}_{source}_'
        sectors=sorted(set(int(v.split('_')[2])for v in z.files if v.startswith(stamp)))
        for s in sectors:
            get=lambda a:z[stamp+str(s)+'_'+a].astype(float)
            n=get('n');t=get('t');dt=n*get('dt')
            y=get('z')[:,j]*1000.
            # Parts per thousand. Use relative errors by bin length.
            p=np.zeros((len(y),7))
            out.append(SimpleNamespace(s=s,key=k,case=source,site=site,t=t,y=y,p=p,dt=dt,n=n,
                                       ref=1000.,sig=np.sqrt(np.median(n)/n)))
    return out
def aps(k,source,site,select='all',fast=False):
    d=read_ap(k,source,site)
    if select!='all':d=[a for a in d if a.s in map(int,select.split('+'))]
    blocks=[process(a,'time',fast)for a in d]
    gid=np.repeat(np.arange(len(blocks)),[len(a.t)for a in blocks])
    cat=lambda name:np.concatenate([getattr(a,name)for a in blocks])
    t=cat('t');w=cat('w');norm=w.mean()
    assert min(np.diff(t))>0.
    lab=dict(key=k,case=source,site=site,method='time',selection=select,fast=int(fast))
    return SimpleNamespace(lab=lab,blocks=blocks,gid=gid,t=t,dt=cat('dt'),y=cat('y'),w=w/norm,sd=norm**(-.5),freq=1./np.ptp(t))
def testlist():
    TESTS.update(Gaia=1.0301135753404402*(1.-1.550519768e-8),rot=1.0302690054734451,
             gaia23=1./.18757139,a23=5.198902114280851,b23=10.986654377171075,b33=4.8213779997091395)
def main():
    tag,task,count=sys.argv[1:4]
    menu=[]
    for k in ('w23','w33','w30'):
        for source in (['QLP']if k=='w30'else ['QLP','SPOC']):
            for site in ('cal','raw'):
                menu.append((k,source,site))
    k,source,site=menu[int(os.getenv('SLURM_ARRAY_TASK_ID',0))]
    root=U/tag;root.mkdir(exist_ok=True)
    testlist()
    d=aps(k,source,site)
    peaks=[];sec=[];nulls=[]
    sels=['all']if task=='all'else [str(a.s)for a in d.blocks]
    for name in sels:
        v=aps(k,source,site,name)
        p=Period(v,res=9)
        a,b=p.report()
        peaks+=a;sec+=b
        if int(count)>0:
            for scheme in ('0.45','2'):
                nulls.extend(p.null(scheme,int(count),0))
        print(k,source,site,name,a[0]['period'],a[0]['amplitude'],a[0]['power'],a[0]['holdout'],flush=True)
    suffix=f'{k}_{source}_{site}'
    save(root/f'power_{suffix}.csv',peaks)
    save(root/f'coherence_{suffix}.csv',sec)
    if nulls:save(root/f'null_{suffix}.csv',nulls)
if __name__=='__main__':main()
