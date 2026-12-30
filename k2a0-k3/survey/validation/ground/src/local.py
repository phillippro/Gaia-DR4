from positions import *
import re,collections
import sys
if len(sys.argv)!=2:raise SystemExit('Optional check requires the local RV archive directory as an argument')
base=Path(sys.argv[1])
alias={}
for v in read('raw/simbad.csv'):
    d,k=closest(float(v['ra']),float(v['dec']))
    if d<1 and k in v['ids']:
        for i in v['ids'].split('|'):
            i=''.join(i.split()).upper()
            if i.startswith(('HD','HIP','GJ','BD','2MASS','TYC','KIC','TIC','HR','CD')):
                alias[i]=k
                if i.startswith('GJ'):
                    for s in ['GL490','GL490A','GJ490']:alias[s]=k
for h in read('results/hipparcos.csv'):
    alias['HIP'+h['hip']]=h['source_id']
    if h['hd']:alias['HD'+h['hd']]=h['source_id']
refs={}
refs['alias_dirs']=[p.name for p in base.iterdir() if p.name.upper() in alias]
for name in ['SOPHIE1','SOPHIE2','SOPHIEPRE','SOPHIEPOST','ELODIE','COVAVEL_H18','star_EDR3_info']:
    out=collections.Counter()
    with open(base/(name+'.csv'),encoding='latin1') as f:
        for r in csv.reader(f,delimiter='|'):
            if not r:continue
            a=''.join(r[0].split()).upper()
            if name=='COVAVEL_H18':a='GJ'+a
            if a in alias:out[alias[a]]+=1
            elif name=='star_EDR3_info' and len(r)>9 and r[9].strip() in stars:out[r[9].strip()]+=1
    refs[name]=dict(out)
r=collections.Counter()
idx=collections.defaultdict(list)
for k,a in stars.items():
    x,y=pos(a)
    for i in [int(x)-1,int(x),int(x)+1]:idx[i].append((k,x,y))
for v in csv.DictReader(open(base/'ESO_RVs.csv',encoding='latin1')):
    try:ra,dec=float(v['tel_targ_alpha']),float(v['tel_targ_delta'])
    except:continue
    if not math.isfinite(ra+dec):continue
    for k,x,y in idx[int(ra)]:
        if math.hypot((x-ra)*math.cos(math.radians(y)),y-dec)*3600<30:r[k]+=1
refs['ESO_RVs']=dict(r)
import json
Path('results/local_checks.json').write_text(json.dumps(refs,indent=2)+'\n')
print(refs)
