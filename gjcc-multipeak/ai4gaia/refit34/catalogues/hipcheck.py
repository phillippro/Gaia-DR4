"""Geometric Hipparcos cross-check (ICRS, linear proper motion)."""
from pathlib import Path
import argparse, csv, io, zipfile
import numpy as np

def unit(ra,dec,pmra,pmde,dt):
    a,d=np.deg2rad([ra,dec])
    pos=np.column_stack([np.cos(a)*np.cos(d),np.sin(a)*np.cos(d),np.sin(d)])
    east=np.column_stack([-np.sin(a),np.cos(a),np.zeros_like(d)])
    north=np.cross(pos,east)
    v=pos+np.radians(dt/3600000.)*(pmra[:,None]*east+pmde[:,None]*north)
    return v/np.linalg.norm(v,axis=1)[:,None]

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('targets', type=Path, help="refit_34.csv")
    p.add_argument('selection',type=Path,help="v06/external/field/selection.csv or equivalent Gaia 2017.5 astrometry")
    p.add_argument('hip2',type=Path,help="hip2.csv, Gaia_DR4_Orbits.zip or hip1.csv")
    p.add_argument('out',type=Path)
    p.add_argument('--gaia-epoch',type=float,default=2017.5)
    args=p.parse_args()
    key=[t['source_id'] for t in csv.DictReader(args.targets.open())]
    g={r['source_id']:r for r in csv.DictReader(args.selection.open()) if r['source_id'] in key}
    assert len(set(key))==len(g)==len(key)
    ga=np.array([[g[k][i] or 'nan' for i in ('ra','dec','pmra','pmdec')] for k in key],dtype=float)
    f=io.TextIOWrapper(zipfile.ZipFile(args.hip2).open('hip2.csv')) if args.hip2.suffix=='.zip' else args.hip2.open()
    reader=csv.DictReader(f)
    if 'rahms' in reader.fieldnames:
        # 263 catalogue entries lack a full solution. Keep their approximate
        # coordinates in a separate angular-separation check with no PM.
        full=[]
        approximate=[]
        for r in reader:
            if r['ra'] and r['de'] and r['pmra'] and r['pmde']:
                full.append([r[k] for k in ('hip','ra','de','pmra','pmde')])
            else:
                h,m,s=map(float,r['rahms'].split())
                d,am,asec=map(float,r['dedms'].split())
                ra=15*(h+m/60+s/3600)
                dec=np.copysign(abs(d)+am/60+asec/3600,d)
                approximate.append([r['hip'],ra,dec,0.,0.])
        assert len(approximate)==263
        static=np.array(approximate,dtype=float)
        hip=np.array(full,dtype=float)
    else:
        static=None
        hip=np.array([[h[i] for i in ('hip','ra','dec','pm_ra','pm_de')] for h in reader],dtype=float)
    assert len(hip)==len(np.unique(hip[:,0]))==117955
    assert np.isfinite(ga[:,:2]).all() and np.isfinite(hip[:,:5]).all()
    out=[dict(source_id=k,gaia_pm_available=int(bool(g[k]['pmra'] and g[k]['pmdec']))) for k in key]
    for epoch,name in [(1991.25,'at_hip'),(args.gaia_epoch,'at_gaia')]:
        hvec=unit(*hip[:,1:5].T,epoch-1991.25)
        for row,s in zip(out,unit(*np.nan_to_num(ga).T,epoch-args.gaia_epoch)):
            if name=='at_hip' and not row['gaia_pm_available']:
                for stem in ['nearest_HIP_', 'sep_arcsec_', 'within_10arcsec_']:
                    row[stem+name]=''
                continue
            dist=np.linalg.norm(hvec-s,axis=1)
            j=dist.argmin()
            sep=np.rad2deg(2*np.arcsin(dist[j]/2))*3600
            row['nearest_HIP_'+name]=int(hip[j,0])
            row['sep_arcsec_'+name]=f'{sep:.4f}'
            row['within_10arcsec_'+name]=int(sep<=10)
    if static is not None:
        staticvec=unit(*static[:,1:].T,0)
        for row,s in zip(out,unit(*np.nan_to_num(ga).T,0)):
            dist=np.linalg.norm(staticvec-s,axis=1)
            j=dist.argmin()
            sep=np.rad2deg(2*np.arcsin(dist[j]/2))*3600
            row['nearest_HIP_no_solution']=int(static[j,0])
            row['approx_sep_no_pm_arcsec']=f'{sep:.4f}'
    print('Hip entries with PM' ,len(hip),'Gaia targets',len(out),'closest at Gaia epoch',min(out,key=lambda t:float(t['sep_arcsec_at_gaia'])))
    with args.out.open('w') as f:
        w=csv.DictWriter(f,fieldnames=out[0].keys())
        w.writeheader()
        w.writerows(out)
if __name__=='__main__':main()
