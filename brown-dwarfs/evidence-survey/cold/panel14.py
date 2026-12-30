"""Build the Hipparcos comparison around HIP 54597 by coordinates only.
No Gaia astrometry quality, orbital elements, Hipparcos solution type
or fit residual enters the ranking. Use each Hipparcos identifier once.
"""
import hipmap as hm
from hipmap import *
from collections import defaultdict,Counter
N=P/'near';W=N/'hip14';W.mkdir(exist_ok=True)
target='5452634262730082176'
def prepare(radius=16.,cap=96):
    hip,kind,x,y,pi,pm,pn,se,sn,sp,n=np.loadtxt(CAT,skiprows=1,usecols=(0,1,4,5,6,7,8,9,10,11,14)).T
    c=np.cos(x);s=np.sin(x);a=np.cos(y);b=np.sin(y)
    t=26.25*math.pi/(180.*3600.e3)
    cart=np.c_[a*c-t*(s*pm+c*b*pn),a*s+t*(c*pm-s*b*pn),b+t*a*pn]
    search=cKDTree(cart/np.linalg.norm(cart,axis=1)[:,None])
    cat=rd(D/'field/hip14long.csv')
    center,=[r for r in cat if r['source_id']==target]
    mid=matrix(*np.deg2rad(vec(center,'ra dec')))[2]
    existing={r['source_id']:r for r in rd(N/'sample.csv')}
    out=[]
    sky=np.stack([matrix(*np.deg2rad(vec(z,'ra dec')))[2]for z in cat])
    L,idx=search.query(sky,k=2);L*=206264806.247
    sep=np.degrees(2.*np.arcsin(.5*np.linalg.norm(sky-mid,axis=1)))
    for j in np.flatnonzero((L[:,0]<1000.)&(L[:,1]>1.e4)):
        z=cat[j];k=idx[j,0];sid=z['source_id']
        if sid==target:
            assert int(hip[k])==54597
            continue
        dm=float(z['phot_g_mean_mag'])-float(center['phot_g_mean_mag'])
        dc=dm-float(z['phot_rp_mean_mag'])+float(center['phot_rp_mean_mag'])
        assert abs(dm)<.71 and abs(dc)<.30001
        out.append(dict(**z,key=sid,field='w14',role='A',id=sid,mag=z['phot_g_mean_mag'],hip=int(hip[k]),sol=int(kind[k]),
            sep=L[j,0],next=L[j,1],epar=sp[k],n=int(n[k]),distance=sep[j],dG=dm,dc=dc,saved=int(sid in existing)))
    counts=Counter(r['hip']for r in out)
    sel=[r for r in sorted(out,key=lambda z:(z['distance'],z['source_id']))if counts[r['hip']]==1][:cap]
    assert len(set(r['source_id']for r in sel))==len(sel)
    for j,r in enumerate(sel):r['rank']=j+1
    save(W/'sample.csv',sel)
    get=[r['source_id']for r in sel if not r['saved']]
    calls=[]
    for i in range(0,len(get),8):
        ids=','.join(get[i:i+8])
        url='https://gea.esac.esa.int/data-server/data?ID='+ids+'&RELEASE=Gaia+DR4&RETRIEVAL_TYPE=EPOCH_ASTROMETRY&FORMAT=csv&DATA_STRUCTURE=DATAMODEL_GAIA&VALID_DATA=false'
        calls.append(dict(key='hip14',ids=ids,file=f'hip14_epoch{i//8:02d}.csv',url=url))
    if calls:save(W/'requests.csv',calls)
    print(len(cat),len(out),len(sel),len(get),len(calls),sel[-1]['distance'],Counter(r['sol']for r in sel))
def clips(root):
    import neighbours
    from unique_visits import reduce
    sel=rd(W/'sample.csv')
    keys={r['source_id']for r in sel}
    raw=[r for r in rd(N/'times.csv') if r['source_id']in keys]
    out=[]
    for rec in rd(W/'requests.csv'):
        p=root/rec['file'];ids=rec['ids'].split(',')
        q=neighbours.parse_file(p,ids)
        out.append(dict(**rec,transits=len(q),size=p.stat().st_size,sha256=sha(p)))
        for r in q:
            a=neighbours.reduce_one(r,'w14')
            if a:raw.append(a)
    uni,rep=reduce(raw)
    n=Counter(r['source_id']for r in uni)
    save(W/'archive.csv',out)
    save(W/'counts.csv',[dict(source_id=r['source_id'],n=n[r['source_id']],hip=r['hip'])for r in sel])
    save(W/'times.csv',uni)
    if rep:save(W/'repeats.csv',rep)
    print(len(keys),len(out),len(raw),len(uni),sum(v>=20 for v in n.values()))
def records(path):
    sel=rd(W/'sample.csv')
    for r in sel:r['hip']=int(r['hip'])
    hm.X=W
    extract(path,sel)
    process(sel,cats={r['source_id']:r for r in sel})
if __name__=='__main__':
    if sys.argv[1]=='plan':prepare()
    if sys.argv[1]=='raw':clips(Path(sys.argv[2]))
    if sys.argv[1]=='hip':records(Path(sys.argv[2]))
