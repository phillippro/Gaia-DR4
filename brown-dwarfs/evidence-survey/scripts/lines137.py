"""Rebuild the exact HD 13724 velocities with line measurements from the same exposures."""
from indicators import *
import numpy as np
src=Path(os.environ.get('BD_13724_DATA',D.parents[3]/'dwarfs/data/combined/HD13724'))
def extract():
    files=[D.parent/'multi-host/input/source/13724_coralie.csv',D.parent/'multi-host/input/final/13724_bisector.csv']
    files+=[src/('HD13724_'+s) for s in ['HARPSpre.dat','PFS.vels','MIKE.vels']]
    save('indicators13724',[dict(file=p.name,bytes=p.stat().st_size,sha256=hashlib.sha256(p.read_bytes()).hexdigest()) for p in files])
    rows=defaultdict(list);seen=set()
    def add(ins,t,v,e,**kw):
        t=float(t)-2400000.5
        assert (ins,t) not in seen
        seen.add((ins,t))
        rows[(ins,int(t+.5))].append(dict(t=t,y=float(v),e=float(e),**kw))
    rejected={r['product'] for r in csv.DictReader(files[1].open())}
    for r in csv.DictReader(files[0].open()):
        if int(r['qc'])!=1 or not float(r['error'])>0 or r['product'] in rejected:continue
        day=r['date'][:10]
        ins=['C98','C07','C14'][int(day>='2007-06-01')+int(day>='2014-11-01')]
        add(ins,r['bjd'],r['rv'],r['error'],BIS=r['bis_kms'],FWHM=r['fwhm_kms'],contrast=r['contrast'])
    for ins,p in zip(('HARPSpre','PFS','MIKE'),files[2:]):
        lines=p.read_text().splitlines()
        for u in lines[1:]:
            if not u.strip():continue
            r=dict(zip(lines[0].split(),u.split()))
            params={};name=ins
            if ins=='HARPSpre':
                params={s.split('_')[0].replace('CONTRAST','contrast'):r[s] for s in ('CRX','dLW','Halpha','FWHM_DRS','CONTRAST_DRS','BIS')}
            if ins=='PFS':
                name+='1' if float(r['BJD'])-2400000.5<58120. else '2'
                # Two distinctly different index scales in the final two nights.
                # Exclude their line measures only, keeping every velocity.
                if float(r['Sindex'])==1 and float(r['Halpha'])>0:params['Halpha']=r['Halpha']
            add(name,r['BJD'],r['RV'],r['eRV'],**params)
    d=np.load(dest/'13724.npz')
    out=[]
    for t,v,e,j in zip(d['tr'],d['yr'],d['er'],d['ii']):
        ins=str(d['ins'][j])
        if ins=='Gaia':continue
        batch=rows.pop((ins,int(t+.5)))
        w=np.array([x['e']**-2 for x in batch])
        tt,yy=np.average([[x['t'],x['y']] for x in batch],weights=w,axis=0)
        err=max(abs(tt-t),abs(yy-v),abs(e-w.sum()**-.5))
        assert err<1e-7,(ins,t,v,e,batch)
        r=dict(inst=ins,t=t,n=len(batch),check=err)
        for k in ('BIS','contrast','FWHM','CRX','dLW','Halpha'):
            r[k]=med([float(x[k]) for x in batch if x.get(k,'') not in ('NA','')])
        out.append(r)
    assert not rows
    save('activity13724',out)
    print(len(seen),len(out),max(q['check'] for q in out))
if __name__=='__main__':extract()
