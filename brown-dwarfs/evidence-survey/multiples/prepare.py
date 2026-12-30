"""Resolve A's known inner orbit before testing an additional B perturbation.

Use unchanged BINARY2 rows from the retrieved Gaia DR4 epoch tables.
Always cast source IDs to strings before attempting a join.
"""
from pathlib import Path
import base64,struct,sys,io
P=Path(__file__).resolve().parent
sys.path.insert(0,str(P.parent/'al189'))
from field_data import read,save,link,transit,table,flag
import numpy as np
ids={'j1559':['1384769474242031616','1384769478538401280'],'j1633':['5809399363316632064','5809399363316630912']}
def split(k,idx):
    F=P/k
    path=F/'EPOCH_ASTROMETRY.votable'
    tree,tab=table(path)
    t=tree.get_first_table()
    # Fixed-size null bit mask, followed by the data for every column.
    size=dict(boolean=1,short=2,long=8,float=4,double=8)
    cols=[(size[c.datatype],c.arraysize) for c in t.fields]
    prefix,rest=path.read_bytes().split(b"<STREAM encoding='base64'>")
    payload,end=rest.split(b'</STREAM>');raw=base64.b64decode(payload)
    assert b'<BINARY2>' in prefix and set(map(str,tab['source_id']))==set(ids[k])
    groups={s:[] for s in ids[k]};cursor=0
    for i,r in enumerate(tab):
        start=cursor;cursor+=(len(cols)+7)//8
        for width,num in cols:
            if num=='*':
                count,=struct.unpack_from('>I',raw,cursor)
                cursor+=4+width*count
            else:cursor+=width*int(num or 1)
        groups[str(r['source_id'])].append(raw[start:cursor])
    assert cursor==len(raw)
    scans=[];check=[]
    for body,s in zip('AB',ids[k]):
        d=tab[tab['source_id']==int(s)]
        assert len(np.unique(d['transit_id']))==len(d) and np.ptp(d['ra0'])<1e-10 and np.ptp(d['dec0'])<1e-10
        p=F/(body+'_single.xml')
        meta=[]
        for c in ['source_id','ra0','dec0']:
            tag='datatype="long"' if c=='source_id' else 'datatype="double" unit="deg"'
            meta.append('<PARAM '+tag+' name="'+c+'" value="'+str(d[c][0])+'"/>')
        a=prefix.replace(b'<TABLE>',b'<TABLE>\n'+'\n'.join(meta).encode('ascii')).replace(
              b'name="obs_time_tcb"',b'name="obs_time_tcb" ref="time_frame"')
        b=base64.encodebytes(b''.join(groups[s]))
        p.write_bytes(a+b"<STREAM encoding='base64'>\n"+b+b'</STREAM>'+end)
        _,sub=table(p)
        np.testing.assert_array_equal(d['transit_id'],sub['transit_id'])
        assert np.all(sub['source_id']==int(s))
        idx.append(dict(file=str(path.relative_to(P)),source=s,n=len(d),sha256=link(path),
                     split=p.name,output_hash=link(p)))
        for mode in ['standard','strict','peaks']:
            y=[dict(r,body=body) for row in sub if (r:=transit(row,mode))]
            y.sort(key=lambda r:r['day'])
            scans+=y
            check.append(dict(pair=k,body=body,source=s,mode=mode,raw=len(d),n=len(y),
               ccd=sum(a['n'] for a in y),blended=sum(flag(r['blended']) for r in d),
               peaks=sum(flag(r['multipeak']) for r in d),median_error=np.median([a['scaled'] for a in y])))
    save(F/'al.csv',scans);save(F/'audit.csv',check)
    return scans
def capture(k,idx):
    F=P/k
    def take(path,out,choose,keep=None,src=None):
        x=[r for r in read(path) if choose(r)]
        assert x,(path,k)
        if keep is not None:x=[{k:r[k] for k in keep.split()} for r in x]
        save(F/out,x)
        idx.append(dict(file=src or path.name,source='both',n=len(x),sha256=link(path),split=out,output_hash=link(F/out)))
    A,B=ids[k]
    d=P.parent.parent/'companion-data'
    m=P.parent.parent/'moons'/'observed'
    names=[d/'raw'/('catalog_%02d.csv'%i) for i in range(3)]
    meta=[r for q in names for r in read(q) if r['source_id'] in (A,B)]
    assert len(meta)==2
    save(F/'sources.csv',meta)
    for f in names:
        n=sum(1 for r in read(f) if r['source_id'] in (A,B))
        if n:idx.append(dict(file=f.name,source='both',n=n,sha256=link(f),split='sources.csv',output_hash=link(F/'sources.csv')))
    take(m/'counterpart_nss_two_body_orbit.csv','orbit.csv',lambda r:r['source_id']==A)
    if k=='j1633':
        take(d/'results'/'gaia_transits.csv','gaia_rv.csv',lambda r:r['source_id'] in (A,B))
        take(d/'input'/'scans.csv','reference.csv',lambda r:r['source_id'] in (A,B))
    else:
        z=P.parents[3]/'gaia-imaging-20261224'/'tables'
        take(d/'results'/'sdss.csv','apogee.csv',lambda r:r['source_id']==A and r['origin']=='ap17')
        take(z/'positions.csv','images.csv',lambda r:r['analysis']=='2m1559',
             'inst jd east north sigma_east sigma_north rho epoch_width_d')
        take(z/'gaia_transits.csv','reference.csv',lambda r:r['analysis']=='2m1559',
             'component source_id transit_id accepted_ccds multipeak blended years_tcb_from_2017p5 parallax_factor source_al_mas psi_rad colour_template')
def verify(k,obs):
    ref={r['transit_id']:r for r in read(P/k/'reference.csv')}
    out=[]
    for r in obs:
        if r['mode']!='standard' or str(r['transit_id']) not in ref:continue
        a=ref[str(r['transit_id'])]
        assert a['source_id']==r['source_id']
        assert r['n']==int(a['n' if k=='j1633' else 'accepted_ccds'])
        out.append((abs(r['y']-float(a['y' if k=='j1633' else 'source_al_mas'])),
         abs(r['pf']-float(a['pf' if k=='j1633' else 'parallax_factor']))))
    print(k,len(out),len(ref),sum(r['mode']=='standard' for r in obs),np.max(out,axis=0))
    assert len(out)>.9*len(ref) and np.max(out)<.001
def main():
    for k in ids:
        idx=[];obs=split(k,idx)
        if '--capture' in sys.argv:capture(k,idx);save(P/k/'manifest.csv',idx)
        verify(k,obs)
if __name__=='__main__':main()
