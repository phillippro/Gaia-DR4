"""Compact numerical input for the simulated search. No training on test stars."""
from astrometry import *
import hashlib
def unroll():
    cache=TMP/'colours';cache.mkdir(exist_ok=True)
    for cohort in ('observation','outer'):
        root=UP/cohort
        desc=json.loads((root/'manifest.json').read_text())
        for file,rec in desc.items():
            if not file.endswith('.raw'):continue
            path=root/'cache'/file
            assert sha(path)==rec['sha256']
            for sid,chunk in table_map(path.read_bytes(),source_ids(rec['url'])).items():
                name=sid+'.csv'
                assert hashlib.sha256(chunk).hexdigest()==desc[name]['sha256']
                (cache/name).write_bytes(chunk)
    return cache
def main():
    path=unroll()
    p=pool()
    stats=read(UP/'output/comparison_stars.tsv')
    stats=stats[stats.method=='median'].set_index('source_id')
    plan=stats[stats.batch.isin(['train','original','adjacent','outer'])]
    assert plan.index.is_unique and len(plan)==182
    frames=[]
    for i,info in enumerate(plan.itertuples()):
        sid=info.Index
        if info.batch in ['train','original']:
            s=p.stars[indices()[sid]]
            assert (info.batch=='train')==(indices()[sid] in p.train)
            a=s.a.copy()
            H,Z=s.H,s.Z
        else:
            root=UP/('observation' if info.batch=='adjacent' else 'outer')
            d=read(root/'roster.tsv').set_index('source_id').loc[sid]
            assert d.status=='included'
            e=st.Epochs(path/(sid+'.csv'),sid,plx=d.parallax,rv=d.radial_velocity if np.isfinite(d.radial_velocity) else 0.)
            assert np.mean((e.gate[e.mask]==4))>=.95
            v=e.reduce()[-1]
            a=pd.DataFrame(e.h,columns=st.BASIS)
            a['year_offset']=e.time
            a['group']=e.groups
            a['row']=e.row
            a['fov']=e.fov
            a['transit_id']=e.ids
            for k in ['ac_rate','zeta','g_mag']:a[k]=e.d[k].values
            for k in st.METHODS:a[k]=v[k]*1000
            H,Z=st.star_features(info.G,info.color),st.visit_features(a,info.G)
        assert len(a)==info.visits and a.group.nunique()==info.groups
        outa=a[['transit_id','year_offset','group',*st.BASIS,*st.METHODS]].copy()
        outa['source_id']=sid
        outa['batch']=info.batch
        outa['side']=info.side
        outa['tier']=info.tier
        for m,method in enumerate(st.METHODS):
            for k in MODELS[1:]:
                b,n=coefficients(sid,m,k)
                assert n==info.n_train
                outa[method+'_'+k]=b[:4]@H+Z@b[4:]
        frames.append(outa)
        if (i+1)%25==0:print('prepared',i+1,flush=True)
    a=pd.concat(frames,ignore_index=True)
    assert a.source_id.nunique()==182 and not a.transit_id.duplicated().any()
    save('simulation_inputs',a,17)
    print(a.groupby('batch').source_id.nunique().to_dict(),a.shape)
if __name__=='__main__':main()
