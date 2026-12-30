from delivery import job,AIP,completed_file,read,esa
import os,time,csv,hashlib,sys
from pathlib import Path
side=int(os.environ['SIDE'])
ids=[r['source_id'] for r in csv.DictReader(open('input/K2A0_1102.csv'))][side::2]
assert len(set(ids))==len(ids)==551
d=Path('raw')
def get(kind,sub,tag):
 f=d/(tag+'.'+kind+'.vot')
 if f.is_file():return
 tap=job(AIP+'tap/async',dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY='SELECT source_id FROM gaiadr4.gaia_source WHERE source_id IN ('+','.join(sub)+')',MAXREC=1000),d/(tag+'.tap'))
 key=job(AIP+'uws/data-delivery',dict(job_id=tap.split('/')[-1],table_name=dict(al='epoch_astrometry',rv='rvs_epoch_parameters_single')[kind]),f.with_suffix('.delivery'))
 completed_file(key+'/results/result',f)
 print('Downloaded',kind,len(sub),f,f.stat().st_size,time.ctime())
for j in range(4):
 failed=[]
 for tag,sub in [('pilot',ids[:28]),('survey',ids[28:])]:
    receipt=d/(tag+'.ids')
    if receipt.exists():assert receipt.read_text().split()==sub
    else:receipt.write_text('\n'.join(sub)+'\n')
    for kind in (sys.argv[1:] or ['al','rv']):
        try:get(kind,sub,tag)
        except Exception as e:
            print('download error',tag,kind,repr(e),time.ctime());failed.append((tag,kind))
            if hasattr(e,'read'):print(e.read(320))
            if getattr(e,'code',0)==429:time.sleep(300)
            if getattr(e,'code',0) in [401,403]:raise
 if not failed:break
 if j<3:time.sleep(40*(2**j))
if failed:raise RuntimeError(str(failed))
