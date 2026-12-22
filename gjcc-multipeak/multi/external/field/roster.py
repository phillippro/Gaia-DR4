"""Flatiron G < 16 controls: construct a source catalogue *before* epoch quality or model filters."""
from grab import *
import pyarrow.parquet as pq,pyarrow.compute as pc
import numpy as np,math,os,json
G='source_id,random_index,ra,dec,phot_g_mean_mag,bp_rp,parallax,parallax_error,tentative_parallax_bias,pmra,pmdec,radial_velocity,radial_velocity_error,rv_used_in_astrometry,ruwe,ipd_frac_multi_peak,ipd_frac_odd_win,ipd_gof_harmonic_amplitude,visibility_periods_used,distance_gspphot,teff,logg,mh,ag,ebpminrp,ap_origin,extinction_origin,l,b,unreliable_astrometry,unreliable_g_photometry,classprob_dsc_combmod_star,phot_variable_best_class'
files=list(csv.DictReader((D/'files.csv').open()))
regions=list(dict.fromkeys(s['region'] for s in files))
def local(i):
 return D/'raw'/Path(i['relative_path']).name
def data(i):
 return [r for r in files if r['region']==i]
def clean(x):
 if isinstance(x,dict):return {str(k):clean(v) for k,v in x.items()}
 if isinstance(x,(list,tuple)):return [clean(v) for v in x]
 if isinstance(x,np.ndarray):return clean(x.tolist())
 if isinstance(x,np.generic):return clean(x.item())
 if isinstance(x,float) and not math.isfinite(x):return None
 return x
def write(path,rows):
 temp=path.with_suffix('.ctmp')
 with temp.open('w',newline='') as h:
  w=csv.DictWriter(h,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
 temp.replace(path)
def dump(path,obj):
 temp=path.with_suffix('.jtmp');temp.write_text(json.dumps(obj,allow_nan=False));temp.replace(path)
def roster(i):
 g,e=data(i)
 ids=pq.read_table(local(e),columns=['source_id']).column(0).to_numpy()
 assert np.all(ids[1:]>=ids[:-1]);lo,hi=int(ids[0]),int(ids[-1])
 Gtab=pq.read_table(local(g),columns=G.split(','),use_threads=False)
 sid=Gtab['source_id'];mag=Gtab['phot_g_mean_mag']
 # Exclude the final ID even if it was not split, so no boundary-truncated cadence may enter.
 selected=Gtab.filter(pc.and_(pc.and_(pc.greater_equal(sid,lo),pc.less(sid,hi)),pc.and_(pc.is_finite(mag),pc.less(mag,16.))))
 sets=[]
 for t in selected.to_pylist():
  s=int(t['source_id']);n=int(np.searchsorted(ids,s,'right')-np.searchsorted(ids,s,'left'))
  sets.append(clean(dict(region=i,order=int(g['order']),bin=int(np.searchsorted([10.,12.,14.],t['phot_g_mean_mag'],'right')),n_raw=n,**t)))
 sets.sort(key=lambda x:(x['bin'],x['random_index']))
 row=dict(region=i,order=int(g['order']),id_start=lo,id_end_exclusive=hi,epoch_rows=len(ids),all_metadata=len(Gtab),parent_n=len(sets),n_with_epochs=sum(r['n_raw']>0 for r in sets),n_precise=sum(bool(r['parallax_error'] and r['parallax'] and r['parallax']/r['parallax_error']>=5) for r in sets),bin_n=np.bincount([r['bin'] for r in sets],minlength=4).tolist())
 print(row,flush=True);return row,sets
def main():
 dat={};tot={}
 while len(dat)<len(regions):
  for i in regions:
   if i in dat or not all(local(f).exists() for f in data(i)):continue
   tot[i],dat[i]=roster(i)
   rows=[t for j in regions for t in dat.get(j,[])]
   write(D/'selection.csv',rows);dump(D/'selection.json',{str(r['source_id']):r for r in rows})
   dump(D/'regions.json',tot)
  if len(dat)<len(regions):raise FileNotFoundError('Run grab.py first, missing raw region files.')
if __name__=='__main__':main()
