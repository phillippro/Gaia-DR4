"""TESS checks for the primary-star periods. A light curve is unresolved
at this scale. No photometric likelihood is added to the orbit calculation.
"""
from robust_summary import *
import numpy as np
from tess72946 import unpack,mad
from pathlib import Path
targets={'g239':'219004642','hd107692':'135165545','hd37216':'416882160'}
def ingest():
    meta=[];bins=[]
    target={a['key']:a['a_id'] for a in read('extended/targets.csv')}
    cat={a['source_id']:a for a in read('extended/input/perspective.csv')}
    for k,tic in targets.items():
        rows=read('inputs/tess_'+k+'_search.csv')
        used=[]
        for x in rows:
            if x['obs_collection']!='TESS' or float(x['t_exptime'])!=120.:continue
            sid=x['target_name'];assert sid==tic
            p=D/'archive/tess'/(x['obs_id']+'_lc.fits')
            u,y,_,_=unpack(p,x);s=u['sector']
            assert s not in used
            used.append(s)
            u['mast']=(D/'inputs'/('tess_'+k+'_search.url')).read_text().strip();del u['hd']
            a=cat[target[k]]
            da=(float(u['ra'])-float(a['ra']))*np.cos(np.deg2rad(float(a['dec'])))*3600.;dd=(float(u['dec'])-float(a['dec']))*3600.
            dy=2000-float(a['ref_epoch'])
            sep=np.hypot(da,dd)
            jsep=np.hypot(da-.001*dy*float(a['pmra']),dd-.001*dy*float(a['pmdec']))
            assert min(sep,jsep)<7.,(k,s,sep,jsep)
            # Remove large isolated flux variations simultaneously from
            # both series to prevent inconsistent observing windows.
            ok=np.ones(len(y),bool)
            for it in range(2):
                f=y[ok,1:3];delta=abs(y[:,1:3]-np.median(f,axis=0))
                ok&=(delta<6.*mad(f)).all(1)
            assert ok.mean()>.75
            v=y[ok];v[:,1:3]=1.e3*(v[:,1:3]/np.median(v[:,1:3],axis=0)-1.)
            u.update(key=k,sid=target[k],offset_ref=sep,offset_J2000=jsep,clipped=int(sum(~ok)),n_good=len(v),first=float(v[0,0]),last=float(v[-1,0]))
            for j,sym in enumerate(['SAP','PDC']):u['mad_'+sym]=mad(v[:,1+j])
            # Three-hour bins. Keep gaps and use no fill values.
            alloc=np.floor(8*v[:,0]).astype(int)
            n=0
            for z in np.unique(alloc):
                r=v[alloc==z]
                if len(r)<23:continue
                q=dict(key=k,sector=s,n=len(r))
                q.update(dict(zip('t sap pdc dx dy cx cy bg'.split(),np.median(r,axis=0))))
                bins.append(q);n+=1
            u['n3h']=n;meta.append(u)
            print(k,s,len(v),n,round(u['crowd'],3),round(u['mad_PDC'],3),flush=True)
        assert len(used)=={'g239':10,'hd107692':5,'hd37216':3}[k]
    summary('tess_stars_visits',meta);summary('tess_stars_bins',bins)
if __name__=='__main__':ingest()
