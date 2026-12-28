"""Predict time groups after repeating the initial CCD fit within each fold.

Sensitivity to the known AF9/row 3/Gate 4 anomaly and to two field offsets.
No learned orbit or cross-star calibration enters these comparisons.
"""
import json, sys, io
from urllib.parse import urlparse, parse_qs
from select_sample import ROOT,BASE,RAW,DATA,save,read,np,pd
from detector_pairs import METHODS, contrasts, summarize
sys.path.insert(0,str(BASE.parent/'independent_validation'/'epoch'))
from data import Epochs
from bright_archive import table_map

def holdout(d):
    b=np.c_[d.h, np.ones(len(d.h)), d.fov-1.5]
    sq=np.zeros((3,2))
    for i in np.unique(d.groups):
        test=d.groups==i
        keep=~test
        if np.linalg.matrix_rank(b[keep])!=7:return None
        v=d.reduce(keep)[-1]
        y=np.column_stack([v[m] for m in METHODS])*1.e3
        for j in range(3):
            X=b[:,:5+j]
            coef=np.linalg.lstsq(X[keep],y[keep],rcond=None)[0]
            e=y[test]-X[test]@coef
            sq[j]+=np.sum(e*e,axis=0)
    return np.sqrt(sq/len(b))

def omit(d,view):
    # Keep times and five-term design identical for within-sample comparison.
    # Use a new CCD fit and remove any visits left with <5 AF points.
    blocked=d.mask & (d.row[:,None]==3) & (d.gate==4) & (np.arange(9)==8)
    mask=d.mask & ~blocked
    k=mask.sum(1)>=5
    B=np.c_[d.h,np.ones(len(d.h)),d.fov-1.5]
    if k.sum()<20 or len(np.unique(d.groups[k]))<10 or np.linalg.matrix_rank(B[k])<7:
        return [dict(removed_ccd=int(blocked.sum()),removed_visit=int((~k).sum())) for _ in METHODS]
    b=np.linalg.lstsq(d.x[mask&k[:,None]],d.y[mask&k[:,None]],rcond=None)[0]
    res=(d.y-d.x@b)*1000.
    w=np.where(mask,d.err**-2,0.)
    vals=np.c_[np.nanmedian(np.where(mask,res,np.nan),axis=1),(w*res).sum(1)/w.sum(1)]
    coef=np.linalg.lstsq(B[k],vals[k],rcond=None)[0]
    raw=np.linalg.lstsq(B[k,:6],vals[k],rcond=None)[0]
    avg=np.linalg.lstsq(B[k],view[METHODS].to_numpy()[k],rcond=None)[0]
    return [dict(removed_ccd=int(blocked.sum()),removed_visit=int((~k).sum()),omit_constant=raw[5,j],
        omit_common=coef[5,j],omit_contrast=coef[6,j],omit_change=coef[6,j]-avg[6,j]) for j in range(2)]

def main():
    frames=read(BASE/'out/field_coverage.tsv').set_index('source_id')
    views={sid:grp for sid,grp in read(BASE/'out/field_visits.tsv').groupby('source_id')}
    packets=json.loads((BASE/'out/field_requests.json').read_text())
    out=[]
    for n,(filename,url) in enumerate(packets.items()):
        ids=parse_qs(urlparse(url).query)['ID'][0].split(',')
        stars=table_map((BASE/'raw'/filename).read_bytes(),ids)
        for sid in ids:
            if sid not in views:continue
            meta=frames.loc[sid]
            d=Epochs(io.BytesIO(stars[sid]),sid,plx=meta.plx,rv=meta.rv)
            view=views[sid]
            assert list(view.transit_id)==list(d.ids.astype(str))
            y=d.reduce()[-1]
            for m in METHODS:np.testing.assert_allclose(view[m],y[m]*1.e3,atol=1.e-6)
            cv=holdout(d)
            om=omit(d,view)
            for j,m in enumerate(METHODS):
                row=dict(source_id=sid,G=meta.G,band=meta.band,method=m,**om[j])
                if cv is not None:
                    row.update(five=cv[0,j],six=cv[1,j],seven=cv[2,j],gain_one=cv[0,j]-cv[1,j],
                               gain_two=cv[0,j]-cv[2,j],gain_second=cv[1,j]-cv[2,j])
                out.append(row)
        if n%5==0:print(n+1,'of',len(packets),'packets,',len(out)//2,'sources',flush=True)
    a=pd.DataFrame(out)
    assert len(a)==942 and not a.duplicated(['source_id','method']).any()
    orig=read(BASE/'out/field_holdout.tsv')
    check=a.merge(orig,on=['source_id','method'])
    np.testing.assert_allclose(check.five,check.raw,atol=5.e-6)
    save('held',a)
    t=summarize(a,['five','six','seven','gain_one','gain_two','gain_second',
                   'omit_constant','omit_common','omit_contrast','omit_change'])
    save('held_summary',t)
    print(t.query("method=='median' and stat in ('gain_second','omit_contrast')").round(2).to_string(index=False))
    print('Done')

if __name__=='__main__':main()
