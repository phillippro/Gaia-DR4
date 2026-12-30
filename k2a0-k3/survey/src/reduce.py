from pathlib import Path
import numpy as np,pandas as pd,os,sys,hashlib
from xml.etree import ElementTree as ET

scalars='source_id transit_id obs_time_bary_corr parallax_factor_al multipeak blended'.split()
vectors='obs_time_tcb scan_pos_angle centroid_pos_al centroid_pos_error_al used_by_agis_al gates'.split()
def parse(p):
 names=[];records=[]
 for _,el in ET.iterparse(p,events=['end']):
    tag=el.tag.split('}')[-1]
    if tag=='FIELD':names.append(el.get('name'))
    elif tag=='INFO' and el.get('name')=='QUERY_STATUS':assert el.get('value')=='OK'
    elif tag=='TR':
        if not records:indices=[names.index(k) for k in scalars+vectors]
        assert len(el)==len(names)
        records.append([el[i].text or '' for i in indices]);el.clear()
 d=pd.DataFrame(records,columns=scalars+vectors)
 for k in scalars[:2]:d[k]=d[k].astype('int64')
 for k in scalars[2:4]:d[k]=pd.to_numeric(d[k],errors='coerce')
 for k in scalars[4:]:d[k]=d[k].isin(['True','true','1','T'])
 assert not d.duplicated(['source_id','transit_id']).any()
 def vec(k):
    z=' '.join(x if x not in ('','None','null','?') else 'nan '*10 for x in d[k]).lower()
    z=z.replace('true','1').replace('false','0').replace('none','nan').replace('null','nan').replace('?','nan')
    return np.fromstring(z,sep=' ').reshape(len(d),10)[:,1:]
 t,a,y,e,ok,g=map(vec,vectors)
 a=np.deg2rad(a)
 m=(ok==1)&(e>0)&(t>0)&np.isfinite(t+a+y+e)
 take=(m.sum(1)>=3)&np.isfinite(d.obs_time_bary_corr+d.parallax_factor_al).values
 w=np.where(m[take],np.maximum(1e-12,e[take])**-2,0.)
 se=w.sum(1)**-.5
 w/=w.sum(1)[:,None]
 def avg(x):return np.sum(w*np.where(m[take],x[take],0),axis=1)
 out=d.loc[take,['source_id','transit_id','multipeak','blended']].copy()
 out['t']=(avg(t)+d.obs_time_bary_corr[take].values)/8.64e13-2739.375
 out['a']=np.arctan2(avg(np.sin(a)),avg(np.cos(a)))
 out['y']=avg(y);out['se']=se;out['pf']=d.parallax_factor_al[take].values
 out['gate']=np.argmax(np.array([avg(g==k) for k in range(13)]),axis=0)
 out['nccd']=m.sum(1)[take]
 return out.sort_values(['source_id','t'])
def run(tag):
 p=Path('raw/'+tag+'.al.vot')
 ids=set(map(int,p.with_suffix('').with_suffix('.ids').read_text().split()))
 sample=pd.read_csv('input/sample.csv').set_index('source_id')
 v=parse(p)
 assert set(v.source_id)<=ids
 counts=sample.loc[sorted(ids),['n','side']].copy()
 assert counts.side.eq(int(os.environ['SIDE'])).all()
 counts['used']=v.groupby('source_id').size().reindex(counts.index,fill_value=0)
 print(tag,'SHA256',hashlib.sha256(p.read_bytes()).hexdigest(),len(ids),v.source_id.nunique(),len(v),'mismatches',sum(counts.n!=counts.used))
 print(counts[counts.n!=counts.used].head())
 counts.to_csv('output/'+tag+'.counts.csv')
 v.to_pickle('work/'+tag+'.pkl')
if __name__=='__main__':
 for tag in sys.argv[1:]:run(tag)
