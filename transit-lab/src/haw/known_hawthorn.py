"""Reproduce known_controls.csv from saved input or run with --refresh for TAP."""
from pathlib import Path
from urllib.parse import urlencode,quote
from urllib.request import urlopen
import csv,sys,io
base=Path(__file__).resolve().parent
def read(filename):
    with (base/filename).open(newline='',encoding='utf8') as f: return list(csv.DictReader(f))
def write(filename,rows):
    with (base/filename).open('w',newline='',encoding='utf8') as f:
        w=csv.DictWriter(f,fieldnames=rows[0].keys())
        w.writeheader()
        w.writerows(rows)

stars={r['tic']:r for r in read('candidates.csv')}
if '--refresh' in sys.argv:
    for table,cols,key in [('pscomppars','pl_name,tic_id,pl_orbper,pl_tranmid','tic_id'),
                           ('toi','tid,toi,tfopwg_disp,pl_orbper,pl_tranmid','tid')]:
        url='https://exoplanetarchive.ipac.caltech.edu/TAP/sync?'+urlencode(
            dict(query=f'select {cols} from {table}',format='csv'))
        with urlopen(url,timeout=90) as f:
            rows=csv.DictReader(io.StringIO(f.read().decode()))
            selected=[r for r in rows if r[key].strip().replace('TIC ','') in stars]
        if not selected: raise ValueError('No matching rows, verify the service response')
        write(f'cross_{table}.csv',selected)

def match(tic,name,status,period,epoch,reference):
    s=stars[tic]
    p,t0=float(period),float(epoch)
    dt=[float(s[c])-t0 for c in ['t1_bjd','t2_bjd']]
    oc=[round((t-p*round(t/p))*24,4) for t in dt]
    note='Both events match within half the published duration.'
    if name=='TOI-6695 b':
        note='TTV system. Linear propagation fails for the first transit. Eberhardt et al. identify the Sector 8 event.'
        reference='https://doi.org/10.3847/1538-3881/adc44e'
    elif max(map(abs,oc))>float(s['duration_h'])/2:
        print('Host match only, verify manually',tic,name,oc)
        return
    return dict(tic=tic,name=name,status=status,period_d=period,epoch_bjd=epoch,reference=reference,
                notes=note,t1_oc_h=oc[0],t2_oc_h=oc[1])
results=[]
for r in read('cross_pscomppars.csv'):
    if r['pl_tranmid'] and r['pl_orbper']:
        entry=match(r['tic_id'].split()[-1],r['pl_name'],'confirmed_planet',
                    r['pl_orbper'],r['pl_tranmid'],
                    'https://exoplanetarchive.ipac.caltech.edu/overview/'+quote(r['pl_name']))
        if entry: results.append(entry)
results.append(match('77437543','TOI-2490 b','brown_dwarf','60.33266','2459180.69430',
                     'https://academic.oup.com/mnras/article/533/3/2823/7737668'))
write('known_controls.csv',sorted(results,key=lambda r:int(r['tic'])))
for r in read('cross_toi.csv'):
    if r['tfopwg_disp'] in ('FA','FP'):
        print('Review separate TOI dispositions manually',r)
