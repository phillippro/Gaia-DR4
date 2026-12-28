"""Collect one primary RV record per survey star. Do not use planet status as a cut."""
from pathlib import Path
from collections import defaultdict, Counter
import csv,hashlib,sys,io,re
import numpy as np
from reduce_scans import save,load

def cls_label(h):return h.lower().replace("hd","").replace("gj","gl")
def slug(n):
    if n.isdigit():return "HD"+n
    if n.startswith('hip'):return n.upper()
    if n.startswith('gl'):return 'GJ'+n[2:]
    return n.upper()

def run(pilot,project,local,legacy,dest):
    raw=legacy.read_bytes()
    assert hashlib.sha1(b'blob '+str(len(raw)).encode()+bytes(1)+raw).hexdigest()=="6e5649431a82f2dc44e40f389be7327ae3cd8a20"
    byname=defaultdict(list)
    for line in csv.DictReader(io.StringIO(raw.decode())):
        byname[line["name"]].append(line)
    targets=load(pilot/'input/targets.csv')
    pos={v['host']:v for v in load(pilot/'results/target_checks.csv')}
    hips={v['host']:v for v in load(pilot/'input/hgca_ids.csv')}
    stars={v["name"]:v for v in load(project/'rv_feasibility/results/targets.tsv','\t')}
    cls={v["name"]:v for v in load(project/'rv_feasibility/inputs/stars.tsv','\t')}
    pri={}
    obs=[]
    ledger=[]
    source=[]
    filenames=defaultdict(dict)
    for folder in ("HARPSpre","HARPSpost","AAT"):
        for p in (local/folder).iterdir():
            if p.name.endswith('_'+folder+('.vels' if folder=='AAT' else '.dat')):
                filenames[folder][p.name.split('_'+folder+'.')[0]]=p
    def append(h,chan,key,primary,sid,hip,m,z,surveys):
        tag=len(ledger)
        records=[]
        nraw=ndup=nbad=0
        seen=set()
        if chan=='CLS':
            for v in byname[key]:
                nraw+=1
                sig=tuple(v[a] for a in v if a)
                if sig in seen:
                    ndup+=1
                    continue
                seen.add(sig)
                records.append((v["jd"],v["mnvel"],v["errvel"],'CLS_'+v['tel'],v["sval"] or 'nan'))
                if v["sval"] in ('-1','-1.0','-99.0','-999.0'):records[-1]=records[-1][:-1]+('nan',)
        else:
            for label in (['AAT'] if chan=='AAT' else ['HARPSpre','HARPSpost']):
                if key not in filenames[label]:continue
                p=filenames[label][key]
                b=p.read_bytes()
                lines=b.decode().splitlines()
                rows=[s.split() for s in lines if s.strip() and not s.startswith(('BJD','#','JD'))]
                source.append(dict(host=h,channel=label,filename=p.name,measurements=len(rows),
                                   sha256=hashlib.sha256(b).hexdigest()))
                for v in rows:
                    nraw+=1
                    sig=(label,*v)
                    if sig in seen:ndup+=1;continue
                    seen.add(sig)
                    records.append((*v[:3],label,v[5] if len(v)>5 else 'nan'))
        for t,y,e,inst,act in records:
            t,y,e=map(float,[t,y,e])
            if not 2400000<t<2500000 or not abs(y)<1e6 or not 0<e<1e5:
                nbad+=1;continue
            try:a=float(act)
            except ValueError:a=np.nan
            if not (0<a<10):a=np.nan
            obs.append((tag,t,y,e,inst,a))
        nr=nraw-ndup-nbad
        assert nr>=1,(h,key)
        times=np.array([v[1] for v in obs[-nr:]])
        assert min(times)>2400000
        ledger.append(dict(star=tag,host=h,primary=chan,main=primary,source_key=key,all_surveys=surveys,
                      dr4=sid,hip=hip,msun=m,feh=z,nraw=nraw,duplicate=ndup,bad=nbad,
                      nobs=nr,span_years=round(np.ptp(times)/365.25,6),
                      cls_msun=cls.get(key,{}).get('mass_c','') if chan=='CLS' else ''))
    for r in targets:
        h=r["host"]
        c=r["best"]
        key=cls_label(h) if c=="CLS" else h
        if c=="AAT":
            key=dict(HD28255b="HD28255B",HD120237A="HD120237",HD214953A="HD214953",HD27442A="HD27442").get(key,key)
        sid=pos[h]['dr4']
        hip=hips.get(h,{}).get("hip","")
        if c=="CLS":pri[key]=h
        append(h,c,key,1,sid,hip,r["Ms3"],r["feh"],r["surveys"])
    assert len(ledger)==1167 and len(pri)==358
    # Extra CLS rows are for the historical benchmark only. They never extend the main sample.
    for key,u in stars.items():
        if key in pri:continue
        append('check_'+slug(key),'CLS',key,0,u["dr4_source_id"] if u["match"]=='pass' else '',
               u["hip"] if u["match"]=='pass' else '',u['msun'],'','CLS')
    instruments=sorted({v[4] for v in obs})
    idx,jd,y,s,inst,act=zip(*obs)
    array=dict(star=np.asarray(idx,np.int16),day=np.asarray(jd),velocity=np.asarray(y),sigma=np.asarray(s),
               instrument=np.asarray([instruments.index(k) for k in inst],np.int8),activity=np.asarray(act),
               labels=np.array(instruments))
    assert len(set(v['host'] for v in ledger))==len(ledger)
    assert len(set(v["dr4"] for v in ledger if v["main"] and v["dr4"]))==1152
    print("input",len(ledger),"stars",len(obs),"measurements",instruments,flush=True)
    for c in ('AAT','CLS','HARPS'):
        v=[d for d in ledger if d['primary']==c and d["main"]]
        print(c,len(v),"observations",sum(r['nobs'] for r in v),"distinct copies omitted",sum(r['duplicate'] for r in v),
              "bad",sum(r['bad'] for r in v),"n>20 and 1y",sum(r["nobs"]>20 and r['span_years']>=1 for r in v),
              "short",[(r["host"],r["nobs"],r["span_years"]) for r in v if r["nobs"]<=20 or r["span_years"]<1][:10],flush=True)
    save(dest/'rv_stars.csv',ledger)
    save(dest/'rv_sources.csv',source)
    np.savez_compressed(dest/'velocities.npz',**array)

if __name__=='__main__':
    run(*map(Path,sys.argv[1:]))
