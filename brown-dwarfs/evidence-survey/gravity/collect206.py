"""Reconstruct averaged coherent ratios for the HD 206893 public pointings.
The commanded fiber offset classifies fields without fitting any orbit.
"""
import numpy as np, sys, os, csv, hashlib, re, subprocess, warnings
from pathlib import Path
D=Path(__file__).resolve().parent
FILES=Path(os.environ.get('BD_OIFITS',D/'archive206'))
catalog=list(csv.DictReader(open(D/'gravity206.csv')))
def save(fn,rows):
    with open(D/(fn+'.csv'),'w') as f:
        w=csv.DictWriter(f,list(dict.fromkeys(k for r in rows for k in r)));w.writeheader();w.writerows(rows)
def header(f):
    with open(f,'rb') as g:raw=g.read(270720)
    hdr={}
    for j in range(0,len(raw)-80,80):
        s=raw[j:j+80].decode('latin1')
        if s[:8]=='END     ':break
        if '=' not in s:continue
        k,v=s.split('=',1)
        if v.strip().startswith("'"):v=v.split("'")[1].strip()
        else:v=v.split('/')[0].strip()
        hdr[k.strip().replace('HIERARCH ESO ','')]=v
    return hdr
def scan(init=False):
    entries=[]
    for i,row in enumerate(catalog):
        if not (326.28<float(row['s_ra'])<326.40):continue
        night=int(float(row['t_min']));name=row['access_url'].split('?')[-1]
        f=FILES/f'{i}.fits'
        if not f.exists():continue
        hdr=header(f)
        if 'INS SOBJ X' not in hdr:continue
        assert abs(float(hdr['MJD-OBS'])-float(row['t_min']))<.0003
        x,y=float(hdr['INS SOBJ X']),float(hdr['INS SOBJ Y'])
        cat=hdr['PRO CATG']
        e=dict(id=i,product=name,bytes=f.stat().st_size,sha256=hashlib.sha256(f.read_bytes()).hexdigest(),
              raw=hdr.get('PRO REC1 RAW1 NAME'),night=night,mjd=float(row['t_min']),block=row['obs_id'],category=cat,
              x=x,y=y,separation=np.hypot(x,y),dit=hdr['DET2 SEQ1 DIT'],ndit=hdr['DET2 NDIT'],res=hdr['INS SPEC RES'],
              pol=hdr['INS POLA MODE'],pipeline=hdr['PRO REC1 PIPE ID'],
              layout='/'.join(hdr.get('ISS CONF STATION%d'%j,'-') for j in range(1,5)))
        entries.append(e)
    if init:save('hd206_prefixes',entries)
    return entries
def audit():
    entries=scan()
    for d in sorted(set(a['night'] for a in entries)):
        q=[a for a in entries if a['night']==d];off=[a for a in q if a['separation']>1.]
        print(d,len(q),','.join(sorted({a['category'] for a in q})),','.join(sorted({a['res']+'/'+a['pol'] for a in q})),
              sum(a['separation']<1 for a in q),set((round(a['x'],1),round(a['y'],1)) for a in off))
def get(fetch=False):
    FILES.mkdir(parents=True,exist_ok=True)
    for row in csv.DictReader(open(D/'hd206_prefixes.csv')):
        path=FILES/(row['id']+'.fits');n=int(row['bytes']);name=row['product']
        assert re.fullmatch('ADP[0-9T.:-]+',name)
        if fetch and not path.exists():
            tmp=path.with_suffix('.part')
            subprocess.run(['curl','-fsSL','--range','0-'+str(n-1),'--retry','4','https://dataportal.eso.org/dataPortal/file/'+name,'-o',str(tmp)],check=True)
            assert hashlib.sha256(tmp.read_bytes()).hexdigest()==row['sha256']
            tmp.rename(path)
        assert path.stat().st_size==n and hashlib.sha256(path.read_bytes()).hexdigest()==row['sha256']
def main(start=0,end=100000,init=False):
    import interferometry as iv
    import prepare as pr
    iv.ID=catalog
    entries=scan(init)
    def shrink(tab,step):
        n=tab['x'].shape[1]//step
        def block(t):return t[:,:n*step].reshape(len(t),n,step)
        x=block(tab['x'])
        for tag in ['','0']:
            v=block(tab['d'+tag]);s=block(tab['s'+tag])
            w=np.zeros_like(s);ok=s>0;w[ok]=1./s[ok]**2
            tot=w.sum(2)
            tab['d'+tag]=(v*w).sum(2)/np.maximum(tot,1.e-40)
            tab['s'+tag]=np.where(tot>0.,1./np.sqrt(np.maximum(tot,1.e-40)),0.)
        tab['x']=x.mean(2)
    old=D/'GRAVI_DISP_MODEL.2017-05-03T08:46:48.435.fits'
    calset={f:(iv.fits.getdata(f,'DISP_MODEL'),iv.fits.getheader(f)['DATAMD5']) for f in [iv.CAL,old]}
    ok=[];bad=[];mapping={};modes={}
    for a in entries:
        if not(start<=a['night']<end) or a['category']!='DUAL_SCI_VIS':continue
        i=a['id'];k=a['night']
        # Classify by absolute fiber pointing to distinguish the two companions.
        body='A' if a['separation']<.001 else ('B' if a['separation']>=150. else 'c')
        if .001<=a['separation']<1.:
            # The 2021-08-27 sequence has no star exactly at zero. The ESO
            # pipeline switches to IMAGING_REF whenever SOBJ_R exceeds 0.001.
            # Rephase the sub-mas star command in readfile just like a target.
            if k==59453:body='A'
            else:
                bad.append(dict(**a,error='sub-mas guide offset excluded'));continue
        try:
            iv.model,iv.CHECK=calset[old if k<58900 else iv.CAL]
            modes[i]=[10] if a['pol']=='COMBINED' else [11,12]
            values=[iv.readfile(i,e) for e in modes[i]]
            x=values[0]
            if len(x['l'])<95:raise ValueError('Low spectral resolution')
            if x['n']%6:raise ValueError('Incomplete row set')
            q=dict(**a,body=body,stamp=np.mean(x['t']),rows=x['n'],channels=len(x['l']),flag=np.mean([v['flag'].mean() for v in values]))
            ok.append(q);mapping[i]=q
        except Exception as ex:
            print('skip',i,repr(ex),flush=True);bad.append(dict(**a,error=repr(ex)));continue
    if bad:save('hd206_skipped_'+str(start),bad)
    pr.exts=lambda i:modes[i]
    keys=sorted(set((r['night'],r['body'],r['res'],r['pol'],r['layout']) for r in ok if r['body']!='A'))
    log=[]
    for night,body,res,pol,layout in keys:
        subset=[r for r in ok if (r['night'],r['res'],r['pol'],r['layout'])==(night,res,pol,layout)]
        off=[r['id'] for r in subset if r['body']==body]
        refs=[r['id'] for r in subset if r['body']=='A']
        if not refs:print('no star',night,body,flush=True);continue
        name='%s_%s'%(night,body)
        assert name not in pr.groups
        center=np.median([[mapping[i]['x'],mapping[i]['y']] for i in off],axis=0)
        pr.groups[name]=(off,refs,center)
        try:tab=pr.entry(name)
        except Exception as ex:
            print('bad group',name,repr(ex),flush=True);continue
        # Reduce R~4000 products to approximately the medium-resolution sampling.
        if tab['x'].shape[1]>900:
            if os.environ.get('BD_206_HIGH_TEST') and night in [60461,60485,60515]:
                np.savez_compressed(FILES/('unbinned_'+name+'.npz'),**tab,center=center)
            shrink(tab,6)
        # One mask and one wavelength vector per group where possible. Round
        # stored complex arrays to float32 precision, promote before analysis.
        tab['d']=tab['d'].astype(np.complex64);tab['s']=tab['s'].astype(np.float32)
        tab['d0']=tab['d0'].astype(np.complex64);tab['s0']=tab['s0'].astype(np.float32)
        out=D/('hd206_'+name+'.npz')
        np.savez_compressed(out,**tab,center=center)
        q=dict(name=name,night=night,body=body,epoch=np.mean(tab['t']),nfiles=len(set(tab['id'])),nref=len(refs),rows=len(tab['id']),
            off=' '.join(map(str,off)),refs=' '.join(map(str,refs)),east=center[0],north=center[1],size=out.stat().st_size)
        print(name,q['rows'],q['size'],flush=True)
        log.append(q)
    save('hd206_groups_'+str(start),log);save('hd206_selected_'+str(start),ok)
if __name__=='__main__':
    if '--audit' in sys.argv:audit()
    elif '--fetch' in sys.argv:get(True)
    elif '--check' in sys.argv:get()
    else:main(int(sys.argv[1]),int(sys.argv[2]),'--init' in sys.argv)
