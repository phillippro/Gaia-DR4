"""Optional refresh of the epoch data. Inputs are the project and Gaia archive exports."""
from pathlib import Path
import collections, csv, hashlib, sys, types, xml.etree.ElementTree as ET
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
def load(p,delim=','):
    with p.open(newline='') as f:return list(csv.DictReader(f,delimiter=delim))
def save(p,rows):
    with p.open("w",newline="") as f:
        w=csv.DictWriter(f, list(rows[0]),lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
def sha(p):
    h=hashlib.sha256()
    with p.open("rb") as f:
        for b in iter(lambda:f.read(2**20),b''):h.update(b)
    return h.hexdigest()
def configure(project,src):
    pins=load(project/'selection/inputs/gaiamock_blobs.tsv','\t')
    for row in pins:
        data=(src/row["path"]).read_bytes()
        assert hashlib.sha1(b'blob '+str(len(data)).encode()+bytes(1)+data).hexdigest()==row['git_blob_sha1']
    assert len(pins)==29
    # Load only the verified, NumPy-only reduction modules, without the simulation library.
    sub=types.ModuleType('scans_dr4')
    sub.__path__=[str(src/'src/gaiamock/dr4')]
    sys.modules['scans_dr4']=sub
    from scans_dr4 import epochs,template,uncertainties
    sys.path.insert(0,str(project/'selection'))
    from dr4_epochs import convert
    return epochs,template,uncertainties,convert

def parse(path,permit):
    byid=collections.defaultdict(list)
    names=[]
    origins={}
    required=set("source_id transit_id multipeak blended parallax_factor_al obs_time_bary_corr used_by_agis_al ccd_proc_flags gates centroid_pos_al centroid_pos_error_al obs_time_tcb scan_pos_angle ra0 dec0".split())
    for _,obj in ET.iterparse(path,events=('end',)):
        tag=obj.tag.split('}')[-1]
        if tag=="FIELD":names.append(obj.get("name"))
        if tag!="TR":continue
        if len(names)!=len(obj):raise ValueError("Invalid row")
        a={k:u.text for k,u in zip(names,obj) if k in required}
        key=a.pop("source_id")
        if key in permit:
            origin=(float(a.pop("ra0")),float(a.pop("dec0")))
            assert origin==origins.setdefault(key,origin)
            byid[key].append(a)
        obj.clear()
    return byid,origins

def run(project,src,temp,legacy,dest):
    epochs,tmp,errors,convert=configure(project,src)
    files=[temp/('meta%d.csv'%i) for i in range(3)]
    meta={v["source_id"]:v for f in files for v in load(f)}
    assert len(meta)==1263 and all(k.isdigit() for k in meta)
    archive=legacy, temp/'obs0.vot', temp/'obs1.vot'
    old=collections.defaultdict(list)
    for v in load(project/'rv_feasibility/inputs/transits.tsv','\t'):old[v['source_id']].append(v)
    rows=[]
    names="source_id transit_id t psi pf y error template perspective".split()
    out={k:[] for k in names}
    marked=set()
    for batch,path in enumerate(archive):
        print("Reading",path.name,flush=True)
        with path.open("rb") as fp:
            fp.seek(-128,2)
            assert b'</VOTABLE>' in fp.read()
        raw,orig=parse(path,set(meta))
        print('AIP',len(raw),sum(map(len,raw.values())),flush=True)
        assert not marked&set(raw)
        for sid in sorted(raw):
            rec=meta[sid].copy()
            star=lambda k:float(rec[k] or 'nan')
            g,c=star('phot_g_mean_mag'),star('bp_rp')
            result=epochs.reduce_epoch_astrometry(map(convert,raw[sid]),gate4=g<epochs.GATE4_G_MAX)
            t,psi,pf,y,er=[np.asarray(result[k],float) for k in epochs.SCIENCE_KEYS]
            tid=np.asarray(result["transit_id"],np.int64)
            n=len(t)
            assert n==len(set(tid)) and np.all(np.diff(t)>=0)
            k,ko=errors.k_for_fit(g,c)
            z=np.nan
            if n:
                assert np.isfinite([t,psi,pf,y,er]).all() and min(er)>0
                tpl=tmp.field_template(t,tid,c)
                vals=[star(key) for key in ('parallax','pmra','pmdec','radial_velocity')]
                pers=epochs.perspective_correction(t,psi,pf,*vals) if np.isfinite(vals).all() else np.zeros(n)
                z=tmp.template_score(t,psi,pf,y-pers,er*k,tpl)
                for key,a in zip(names,(np.full(n,int(sid),np.int64),tid,t,psi,pf,y,er,tpl,pers)):
                    out[key].append(a)
            if batch==0:
                assert [int(v["transit_id"]) for v in old[sid]]==list(tid)
                for key,a in zip(epochs.SCIENCE_KEYS,(t,psi,pf,y,er)):
                    np.testing.assert_allclose(a,[float(v[key]) for v in old[sid]],rtol=1e-12,atol=1e-12)
            rec.update(batch=batch,ra0=orig[sid][0],dec0=orig[sid][1],raw=len(raw[sid]),n=n,
                       span_days=np.ptp(t)*365.25 if n else 0,k=k,k_origin=ko,
                       template_score=z,use_template=int(np.isfinite(z) and abs(z)>=4),
                       visibility=int(1+np.sum(np.diff(t)*365.25>4)) if n else 0)
            rows.append(rec)
            marked.add(sid)
        print('Batch',batch,"retained",sum(v['n'] for v in rows if v['batch']==batch),flush=True)
        del raw
    for sid in sorted(set(meta)-marked):
        row=meta[sid].copy()
        row.update(batch=-1,ra0='',dec0='',raw=0,n=0,span_days=0,k='',k_origin='',template_score='',use_template=0,visibility=0)
        rows.append(row)
    print("No product",len(set(meta)-marked),"kept >=13",sum(v["n"]>=13 for v in rows),flush=True)
    save(dest/'gaia_meta.csv',sorted(rows,key=lambda r:r['source_id']))
    np.savez_compressed(dest/'gaia_visits.npz',**{k:np.concatenate(v) for k,v in out.items()})
    save(dest/'scan_sources.csv',[dict(file=v.name,size=v.stat().st_size,sha256=sha(v)) for v in files+list(archive)])

if __name__=='__main__':
    run(*map(Path,sys.argv[1:]))
