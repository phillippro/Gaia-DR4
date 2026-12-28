"""An independent check using CLS I with exactly its own recovery criterion and stars."""
from pathlib import Path
import numpy as np,sys,hashlib,csv,tarfile,io
from reduce_scans import sha,save,load
def run(project,tar,dest):
    assert sha(tar)=='cc9454a4914186030abedaf26f97eeed9b59f9d5a16cd71e3bce9f6082c442ad'
    f=project/'rv_feasibility'
    stars={v['name']:v for v in load(f/'results/targets.tsv','\t')}
    vals={v['name']:v for v in load(f/'inputs/stars.tsv','\t')}
    pins={v['path']:v for v in load(f/'inputs/sources.tsv','\t')}
    targets={v['source_key']:v for v in load(dest/'rv_stars.csv') if v['primary']=='CLS'}
    keys=list(stars)
    assert len(set(targets)&set(keys))==len(keys)==546
    labels=[dict(idx=i,name=k,star=targets[k]['star'],m=vals[k]['mass_c'],dm=vals[k]['mass_err_c'],
           main_cls=targets[k]['main'],match=stars[k]['match'],dr4=stars[k]['dr4_source_id']) for i,k in enumerate(keys)]
    save(dest/'california.csv',labels)
    ev=[dict(idx=keys.index(v['hostname']),**v) for v in load(f/'inputs/signals.tsv','\t') if v['hostname'] in stars and v['status'] in ('C','K')]
    save(dest/'california_events.csv',ev)
    rows=[]
    seen=set()
    with tarfile.open(tar,'r|gz') as stream:
        for entry in stream:
            top,_,rel=entry.name.partition('/')
            if rel not in pins:continue
            assert top=='CLSI-689d49178f8cab5a0c8d5291035786423c530953' and rel not in seen
            seen.add(rel)
            blob=stream.extractfile(entry).read()
            assert hashlib.sha1(b'blob '+str(len(blob)).encode()+b'\0'+blob).hexdigest()==pins[rel]['sha1']
            name=Path(rel).name.split('_recoveries.csv')[0]
            if name not in stars:continue
            i=keys.index(name)
            data=list(csv.DictReader(io.StringIO(blob.decode())))
            assert len(data)==len(set(v['Unnamed: 0'] for v in data))==1000
            for r in data:
                a=float(r['inj_au']);m=float(r['inj_msini'])/317.8284065946748
                if not (.25<a<18 and .15<m<40):continue
                hit=r['recovered']=='True'
                rows.append((i,int(r['Unnamed: 0']),float(r['inj_period']),a,m,float(r['inj_e']),int(hit),
                             float(r['rec_period']) if hit else 0,float(r['rec_msini'])/317.8284065946748 if hit else 0,
                             float(r['inj_tp']),float(r['inj_w']),float(r['inj_k'])))
    assert set(pins)==seen
    raw=np.asarray(sorted(rows))
    assert np.isfinite(raw).all() and len(np.unique(raw[:,0]))==len(keys)
    np.savez_compressed(dest/'california_trials.npz',**{k:raw[:,i].astype('i2' if i in (0,1,6) else 'f8') for i,k in enumerate('idx trial p a m e hit recovered_p recovered_m'.split())})
    np.savez_compressed(dest/'california_design.npz',idx=raw[:,0].astype('i2'),trial=raw[:,1].astype('i2'),
                  tp=raw[:,9],omega=raw[:,10],K=raw[:,11])
    print(len(seen),'blobs checked,',len(keys),'targets,',len(rows),'injections in use,',len(ev),'K/C orbits across all masses and radii')
if __name__=='__main__':run(*map(Path,sys.argv[1:]))
