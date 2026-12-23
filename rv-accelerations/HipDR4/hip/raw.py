from pathlib import Path
import zipfile,os,hashlib,io,time,re
import numpy as np,pandas as pd
hkeys='hip mce nres nc isol_n sce f2 f1 hp bv varann nob nr ra dec plx pmra pmdec e_ra e_dec e_plx e_pmra e_pmdec dpmra dpmdec e_dpmra e_dpmdec ddpmra ddpmdec e_ddpmra e_ddpmdec upsra upsdec e_upsra e_upsdec cosmic'.split()
def parse(src):
 lines=src.splitlines()
 values=[float(u) if b'---' not in u else np.nan for j in [6,8,10] for u in lines[j][1:].split()]
 assert len(values)==len(hkeys),(len(values),len(hkeys),lines[:13])
 head=dict(zip(hkeys,values))
 arr=np.fromstring(b' '.join(lines[13:]),sep=' ').reshape(-1,7)
 assert len(arr)==head['nres']
 return head,arr
def run():
 p=pd.read_csv('../parent.csv',usecols=['hip','source_id']).set_index('hip').source_id.to_dict()
 assert len(p)==10307
 z=zipfile.ZipFile('ResRec_JavaTool_2014.zip')
 files={int(Path(i).stem[1:]):i for i in z.namelist() if re.search(r'(?:^|/)H\d{6}\.d$',i)}
 print('all files',len(files),'targeted',len(p),'missing',p.keys()-files.keys(),flush=True)
 out=[];hdr=[];fail=[]
 for h in sorted(p.keys() & files.keys()):
  src=z.read(files[h])
  try:head,a=parse(src)
  except Exception as err:print(h,str(err)[:100],flush=True);fail.append(h);continue
  assert h==head['hip']
  head['source_id']=p[h];head['raw_hash']=hashlib.sha256(src).hexdigest()
  head['norbits']=len(np.unique(a[:,0])); head['nnegative_all']=(a[:,6]<=0).sum();head['nnegative_nob']=(a[:int(head['nob']),6]<=0).sum()
  hdr.append(head);out.append(np.column_stack([np.full(len(a),h),np.arange(len(a)),a]))
 d=pd.DataFrame(hdr)
 for k in 'hip mce nres nc isol_n sce f1 varann nob nr'.split():d[k]=d[k].astype('int64')
 d['extra']=d.nres-d.nob
 w=pd.DataFrame(np.vstack(out),columns=['hip','row','iorb','t','pf','s','c','res','sres'])
 for k in ['hip','row','iorb']:w[k]=w[k].astype('int32')
 w.to_parquet('raw.parquet',compression='zstd',index=False)
 d.to_csv('headers.csv',index=False)
 print('fail',fail,'ok',len(d),'scans',len(w),flush=True)
 print(d.groupby(['isol_n']).agg(n=('hip','size'),n_add=('extra',lambda x:(x>0).sum()),n_sum=('extra','sum')).to_string())
 print(d[d.extra>3][['hip','isol_n','nres','nob','norbits','extra','nr','nnegative_all','nnegative_nob','f2']].to_string(index=False))
 print(d[d.nr!=d.nnegative_nob][['hip','isol_n','nres','nob','norbits','extra','nr','nnegative_all','nnegative_nob','f2']].head(16).to_string(index=False))
 print(d[d.isol_n%10==3][['hip','upsra','upsdec']])
if __name__=='__main__':
 from fetch_hip import run as fetch
 fetch()
 run()
