"""Disjoint RV selections with one zero point and jitter per era.
The public fit requires no PFS/MIKE data or author RV compilation.
"""
import sys,json,csv,hashlib
from collections import OrderedDict
from functools import lru_cache
import numpy as np
from archive_headers import ROOT,OUT,WORK
sys.path.insert(0,str(ROOT/'inference'))
from setup_fit import make,JD,relative,ROOT,OUTPUT,OPTIONS,arrays
import model
from joint import load_rv
from predictions import table, q, read, orbit, Time

DACE=OUTPUT/'public_rv.json'
PUBLIC=OUT/'archive.csv'
SAMPLES=OUT/'samples'
# Predetermined calendar dates (noon TDB). Applying the same cut to each
# instrument avoids learning a window separately under each deleted fit.
PASSAGES={5:2453777,11:2456937,13:2457990,16:2459570}
RV_KEYS={'CORALIE98':'C98','CORALIE07':'C07','CORALIE14':'C14','KECK_pre':'Keck1','KECK_post':'Keck2','PFS_pre':'PFS1','PFS_post':'PFS2','MIKE':'MIKE','CORAVEL':'CORAVEL'}
def sha(f):return hashlib.sha256(f.read_bytes()).hexdigest()

def era(row):
    day=row['origin'].split('CORALIE.')[1][:10]
    return 'CORALIE98' if day<'2007-06-01' else ('CORALIE07' if day<'2014-11-01' else 'CORALIE14')
def records():
    r=list(csv.DictReader(PUBLIC.open()))
    assert len(r)==446 and len(set(x['origin'] for x in r))==446
    for x in r:
        assert x['mask']=='G8' and x['pipeline']=='espdr/3.6.0'
        x['era']=era(x)
        x['ok']=int(x['rv_quality'])==1 and float(x['err_mps'])>0
        x['values']=[float(x[k]) for k in ['BJD_TDB','RV_mps','err_mps']]
    return r

def dace():
    p=json.loads(DACE.read_text())['parameters']
    d={z['variableName']:next((v for k,v in z.items() if k.endswith('Values')),[]) for z in p}
    sets={}
    for i,ins in enumerate(d['instrument_name']):
        assert d['status_public'][i]
        if not d['drs_qc'][i] or not d['is_latest_drs'][i]:continue
        if d['source_product_file_ext'][i] not in ('PUB','POSTDRS_A'):continue
        if ins=='HIRES':assert d['pub_bibcode'][i]=='2017arXiv1702.03571'
        sets.setdefault(ins,[]).append([d['rjd'][i]+2400000,d['rv'][i],d['rv_err'][i]])
    return {k:np.array(v) for k,v in sets.items()}

@lru_cache(None)
def velocity_groups(source):
    rows=records()
    rv=OrderedDict()
    hashes={'CORALIE_DR1_archive.csv':sha(PUBLIC)}
    use_public=source.startswith('public') or source in ('coralie','coravel')
    for key in ['CORALIE98','CORALIE07','CORALIE14']:
        arr=np.array([x['values'] for x in rows if x['era']==key and (x['ok'] or source=='allflags')])
        if source=='late' and key=='CORALIE98':continue
        if source in ('omit98','public_late') and key=='CORALIE98':continue
        if source=='omit07' and key=='CORALIE07':continue
        if source=='omit14' and key=='CORALIE14':continue
        if source in ('trim','public_trim'):arr=arr[arr[:,2]<15.]
        rv[key]=arr
    if use_public:
        if source!='coralie':
            s=dace()
            k=s['HIRES']
            assert len(k)==17
            rv['KECK_pre']=k[k[:,0]<2453237]
            rv['KECK_post']=k[k[:,0]>=2453237]
            if source=='coravel':rv['CORAVEL']=s['CORAVEL']
            hashes['public_DACE']=sha(DACE)
    else:
        # Read only the three non-CORALIE series. Do not stack old reductions.
        for ins in ['MIKE','KECK','PFS']:
            if source=='noPFS' and ins=='PFS':continue
            f=model.ROOT/('HD4113_'+ins+'.vels')
            data=np.loadtxt(f,skiprows=1,usecols=[0,1,2])
            if ins=='PFS' and source=='no_recent':data=data[data[:,0]<2459580.5]
            hashes[f.name]=sha(f)
            if ins=='MIKE':rv[ins]=data
            else:
                edge={'KECK':2453237,'PFS':2458119.5}[ins]
                rv[ins+'_pre']=data[data[:,0]<edge]
                rv[ins+'_post']=data[data[:,0]>=edge]
    if source.startswith('omitpass_'):
        center=PASSAGES[int(source.split('_')[1])]
        rv=OrderedDict((key,block[abs(block[:,0]-center)>=12.]) for key,block in rv.items())
    if source in ('nightly','public_nightly'):
        for k,r in rv.items():
            nights=r[:,0].astype(int)
            means=[]
            for t in np.unique(nights):
                a=r[nights==t]
                w=a[:,2]**-2
                means.append([*np.average(a[:,:2],weights=w,axis=0),w.sum()**-.5])
            rv[k]=np.array(means)
    times=np.vstack(list(rv.values()))[:,0]
    assert len(np.unique(times))==len(times)
    for k,r in rv.items():
        assert r.shape[0]>=2 and r.shape[1]==3 and np.all(np.isfinite(r)) and np.all(r[:,2]>0)
        # Subtract only a known constant to improve numerical conditioning.
        rv[k]=r[r[:,0].argsort()].copy()
        if k.startswith('CORALIE') or k=='CORAVEL':rv[k][:,1]-=5000.
    return rv,hashes

@lru_cache(maxsize=8)
def data_matrix(source,frame):
    path=WORK/'hip2'/'public'/'HD4113_hip2.abs' if source.endswith('_esa') else None
    return arrays(frame,rv_input=velocity_groups(source),hipfile=path)

def assemble(source='extended',case='joint',**changes):
    rv,h=velocity_groups(source)
    frame=changes.get('frame',OPTIONS[case].get('frame','global'))
    m=make(case,rv_input=(rv,h),base_arrays=data_matrix(source,frame),**changes)
    m.meta['rv_source']=source
    m.meta['hip_source']='ESA Java 2014' if source.endswith('_esa') else 'project Hipparcos-2'
    m.meta['rv_keys']=[RV_KEYS[k] for k in rv]
    m.meta['subtracted_mps']={k:(5000. if k.startswith('CORA') else 0.) for k in rv}
    return m

def inspect():
    archive=records()
    all_dates={a['origin']:a for a in archive}
    pub=dace()
    import collections
    print('By era',collections.Counter((x['era'],x['ok']) for x in archive))
    print('DACE', {k:len(v) for k,v in pub.items()})
    d=read('main');d={k:x[::100] for k,x in d.items()}
    ranges=[]
    for key,r in velocity_groups('extended')[0].items():
        t,v,s=r.T
        model_rv=np.median(orbit(d,'b',t)[1]+orbit(d,'C',t)[1],axis=0)
        y=v-model_rv;off=np.median(y)
        a=y-off; n=len(r)
        sig=np.median(abs(a))*1.4826
        bad=np.where(np.abs(a)>5.*np.hypot(s,sig))[0]
        print(key,len(r),Time(t.min(),format='jd').isot[:10],Time(t.max(),format='jd').isot[:10],
           'med error/offset/scatter',np.round([np.median(s),off,sig,np.std(a)],2),'deviant',[(round(float(t[i]),3),round(a[i],1),round(s[i],1)) for i in bad][:7],flush=True)
        ranges.append(dict(era=key,n=n,nights=len(set(t.astype(int))),first=Time(t.min(),format='jd').isot[:10],
            last=Time(t.max(),format='jd').isot[:10],median_error=np.median(s),sd=np.std(a),robust_scatter=sig))
    table(OUT/'inventory.csv',ranges)
    print('Public',[(k,len(r)) for k,r in velocity_groups('public')[0].items()])
    for key,r in pub.items():
        if key not in ('CORALIE98','CORALIE07'):continue
        obs=np.array([x['values'] for x in archive if x['era']==key])
        j=np.argmin(abs(obs[None,:,0]-r[:,None,0]),axis=1)
        pairs=obs[j]-r
        print('DACE',key,len(set(j)),len(r),'absolute median and max |dt,dv,de|',np.quantile(abs(pairs),[.5,1],axis=0))
    print('Rejected:',[(x['date_obs'],x['err_mps'],x['rv_quality']) for x in archive if not x['ok']])
if __name__=='__main__':inspect()
