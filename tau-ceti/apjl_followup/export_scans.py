"""Emit compact reusable scan designs with IDs and AL observations in microarcseconds."""
from paths import *
import astrometry as a
from kepler import constants, pal
import sys
def export():
    orient=out('orientation').set_index('source_id')
    elems=out('oa_elements').set_index('source_id',drop=False)
    stars=out('epoch_statistics').set_index('source_id')
    frames=[]
    for sid,b in stars.iterrows():
        d=a.epoch(sid)
        v=d.reduce()[-1]
        x=pd.DataFrame(d.h,columns=['east','north','mu_e','mu_n','pf'])
        x.insert(0,'source_id',sid)
        x['transit_id']=d.ids
        x['year_offset']=d.time
        x['fov']=d.fov
        x['row']=d.row
        x['group']=d.groups
        x['ccd']=d.mask.sum(1)
        x['fz']=d.d.parallax_factor_ac.values
        x['g4']=(d.mask&(d.gate==4)).sum(1)
        x['sat']=(d.mask&d.sat).sum(1)
        for j,key in enumerate(a.st.METHODS):x[key]=v[key]*1000.
        if sid in orient.index:
            r=elems.loc[sid]
            s=pal(d.time*Y,d.h,r.P,r.e,r.t0)
            x['template']=s@constants(r)
            if orient.loc[sid,'eligible']:
                meta=d.d.copy()
                meta['fov']=d.fov;meta['row']=d.row;meta['year_offset']=d.time
                Z=a.st.visit_features(meta,b.G)
                H=a.st.star_features(b.G,b.color)
                for j,key in enumerate(a.st.METHODS):
                    for name in ['old','visits']:
                        beta,n=a.coefficients(sid,j,name)
                        x[key+'_'+name]=beta[:4]@H+Z@beta[4:]
        frames.append(x)
    y=pd.concat(frames,ignore_index=True)
    assert len(y)==stars.n_visit.sum() and y.source_id.nunique()==226
    assert not y[['source_id','transit_id']].duplicated().any()
    assert y.ccd.sum()==157730
    print('Scans and sources',len(y),y.source_id.nunique())
    save('scans',y,17)
    co=[]
    for code,name in enumerate(a.st.METHODS):
        for key in ['old','visits']:
            for sid in ['full']+list(stars.index[stars.index.isin(set(a.pool().s.source_id.iloc[a.pool().train]))]):
                v,n=a.coefficients(sid,code,key)
                co.append(dict(method=name,model=key,exclude=sid,ntrain=n,**dict(zip(a.st.HKEYS+a.st.ZKEYS,v))))
    save('coefficients',co,17)
if __name__=='__main__':export()

