"""Gaia DR4 AL reduction, no catalogue residuals or RV elements in the fit."""
import csv, math, collections, gzip, re
from pathlib import Path
from xml.etree import ElementTree as ET
import numpy as np
R=Path('results')
def csvread(path):
    with open(path,encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def write(path,rows):
    with open(path,'w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0].keys()); w.writeheader();w.writerows(rows)
def iter_aip():
    names=[]
    for _,el in ET.iterparse(gzip.open('raw/epoch.vot.gz','rb'),events=['end']):
        tag=el.tag.split('}')[-1]
        if tag=='FIELD':names.append(el.get('name'))
        if tag=='INFO' and el.get('name')=='QUERY_STATUS':assert el.get('value')=='OK'
        if tag=='TR':
            assert len(el)==len(names)
            yield dict(zip(names,[v.text or '' for v in el]))
            el.clear()
def vector(s):
    return s.strip('()[]').replace(',',' ').split()
def reduce(row):
    # Index 0 is Sky Mapper. Mean all design columns over the same AF CCDs.
    ok=vector(row['used_by_agis_al'])
    if not ok:return
    assert len(ok)==10
    ii=[i for i,v in enumerate(ok) if i and v.lower() in ('true','1')]
    if len(ii)<5:return
    t,ang,x,err,gates=[vector(row[k]) for k in ('obs_time_tcb','scan_pos_angle','centroid_pos_al','centroid_pos_error_al','gates')]
    if not row['parallax_factor_al'] or not row['obs_time_bary_corr']:return
    pf=float(row['parallax_factor_al']);cor=float(row['obs_time_bary_corr'])
    if not math.isfinite(pf+cor):return
    vals=[]
    for j in ii:
        if any(v[j] in ('None','null','?') for v in (t,ang,x,err)): continue
        tj=(float(t[j])+cor)/86400e9/365.25-7.5
        a=math.radians(float(ang[j]));s=float(err[j]);y=float(x[j])
        if not math.isfinite(a+s+y+tj) or s<=0 or abs(tj)>5:continue
        vals.append((1/s**2,tj,math.sin(a),math.cos(a),y))
    if len(vals)<5:return
    w=sum(x[0] for x in vals)
    tm,E,N,Y=[sum(z[0]*z[k] for z in vals)/w for k in range(1,5)]
    g4=int('4' in gates[1:])
    m,b=[int(row[k].lower() in ('true','1')) for k in ('multipeak','blended')]
    return [row['source_id'],row['transit_id'],tm,E,N,pf,Y,w**-.5,len(vals),m,b,g4]
def do():
    catalogs=csvread('../results/host_screen.csv')
    sid={r['source_id']:r['host'] for r in catalogs}
    seen=set(); raw=collections.Counter(); out=[]; refs=collections.defaultdict(set)
    for r in iter_aip():
        s=r['source_id'];pair=(s,r['transit_id'])
        assert s in sid and pair not in seen
        seen.add(pair);raw[s]+=1;refs[s].add((r['ra0'],r['dec0']))
        a=reduce(r)
        if a:out.append(a)
    assert all(len(t)==1 for t in refs.values())
    out.sort(key=lambda x:(x[0],x[2]))
    d={(v[0],v[1]):v for v in out}
    dif=[]
    for r in csvread('raw/initial.csv'):
        z=reduce(r);v=d.get((r['source_id'],r['transit_id']))
        assert (v is None)==(z is None)
        if v:
            assert v[8:]==z[8:]
            dif.append(np.abs(np.array(z[2:8])-np.array(v[2:8])))
    dm=np.max(dif,axis=0)
    print('ESA crosscheck',len(dif),'max differences',dm)
    assert dm[4]<.0002 and dm[5]<1.e-5
    with gzip.open(R/'transits.csv.gz','wt',newline='') as f:
        w=csv.writer(f);w.writerow('source_id transit_id t_yr E N pf y_mas error_mas nccd multipeak blended gate4'.split());w.writerows(out)
    keep=collections.Counter(v[0] for v in out)
    write(R/'coverage.csv',[dict(host=sid[k],source_id=k,raw=raw[k],n=keep[k]) for k in sid])
    print('raw',len(raw),len(seen),'used',len(keep),len(out),'CCDs',sum(v[8] for v in out))
    print('fewer than 25',[(sid[s],raw[s],keep[s]) for s in sid if keep[s]<25])
if __name__=='__main__':do()
