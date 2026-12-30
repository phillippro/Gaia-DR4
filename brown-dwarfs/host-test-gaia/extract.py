"""Verify the Gaia snapshot and export just the HD 206893 A measurements."""
from pathlib import Path
import csv,hashlib,json
import numpy as np
import pyarrow.parquet as pq
D=Path(__file__).resolve().parent
ROOT=D.parents[1]/'rv-accelerations'/'gaia_only'
ID=6843672087120107264
REF='90359cd1e0169e15730e90cedb4ce2149b37d736'
def rows(file):
    return list(csv.DictReader(open(file),delimiter='\t'))
def write(file,records):
    with (D/'input'/file).open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(records[0]),lineterminator='\n')
        w.writeheader()
        w.writerows(records)
def main():
    hashes={}
    for name in ['inputs.sha256','upstream.sha256']:
        hashes[name]={s.split()[1]:s.split()[0] for s in (ROOT/name).read_text().splitlines() if s.strip()}
    log=dict(snapshot=REF,source_id=str(ID),files={})
    al=[];rv=[]
    for path,digest in hashes['inputs.sha256'].items():
        if not (path.startswith(('al/','vel/rv.parquet/')) or path=='acc_full.parquet'):continue
        file=ROOT/'inputs'/path
        assert hashlib.sha256(file.read_bytes()).hexdigest()==digest==hashes['upstream.sha256'][path]
        data=pq.read_table(file,filters=[('source_id','=',ID)],use_threads=False).to_pylist()
        if not data:continue
        log['files'][path]=dict(sha256=digest,rows=len(data))
        if path.startswith('al/'):al.extend(data)
        elif path.startswith('vel/'):rv.extend(data)
        else:cat=data[0]
    al=sorted(al,key=lambda r:r['t'])
    assert len(set(r['transit_id'] for r in al))==len(al)==56
    assert all(r['sig']>0 and r['source_id']==ID for r in al)
    rv=sorted((r for r in rv if r['inst']=='G' and r['robust']),key=lambda r:r['t'])
    assert len(rv)==51
    print('RV example',str(rv[0])[:350],flush=True)
    info=next(r for r in rows(ROOT/'results/source_info.tsv') if r['source_id']==str(ID))
    for col in ['hd','hip','ra','dec','pmra','pmdec','rv_used_in_astrometry','astrometric_jitter','solution_type','ruwe',
                'acceleration_ra','acceleration_dec','derivative_acceleration_ra','derivative_acceleration_dec','parallax',
                'acceleration_ra_error','acceleration_dec_error','derivative_acceleration_ra_error','derivative_acceleration_dec_error','parallax_error','nr','ng','al_span','compression_norm']:
        log[col]=info[col]
    assert info['hd']=='206893' and info['hip']=='107412'
    assert all(abs(r['ra0']-float(info['ra']))<1.e-6 and abs(r['dec0']-float(info['dec']))<1.e-6 for r in al)
    for col in ['pmra','pmdec','parallax','acceleration_ra','derivative_acceleration_dec']:
        assert abs(float(cat[col])-float(info[col]))<1e-8
    log['sig_median_mas']=float(np.median([r['sig'] for r in al]))
    for row in al+rv:row['mjd_tcb']=57936.375+365.25*row['t']
    log['min_mjd']=al[0]['mjd_tcb']
    log['max_mjd']=al[-1]['mjd_tcb']
    write('gaia_al.csv',al)
    keys=['source_id','t','mjd_tcb','rv','err','inst','robust']
    write('gaia_rv.csv',[{key:r[key] for key in keys} for r in rv])
    (D/'input'/'source.json').write_text(json.dumps(log,indent=2)+'\n')
    print(json.dumps(log))
if __name__=='__main__':main()
