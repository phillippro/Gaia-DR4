"""Rebuild missing master calibrations for two HD 206893 MEDIUM visits.

Use 2019 raw files in their own environment. Do not represent any generated
file as an ESO archive ID. Test against the archived time-averaged OIFITS
with independent baselines, timestamps, wavelength and complex VISDATA.
The EOP file available today need not match the 2025 Phase 3 input.
"""
from pi_visit import R,S,read,save,link,sha
from pathlib import Path
import os,sys,re,time,csv,fcntl,subprocess,shutil,hashlib,json
from astropy.io import fits
import numpy as np
mode,night,*subset=sys.argv[1:]
assert mode in ('cal','master','exposures','reduce','products','help')
assert night in ('58681','58708')
tag='h206'
isoyear='2019-07-17' if night=='58681' else '2019-08-13'
prefix=S/'toolchain'/'local'
project=S/'sets'/('legacy_'+night)
out=project/'gravity';work=project/'eso_work';refs=project/'Phase3'
for f in [out,out/'integrations',work/'run',work/'raw',work/'cal',work/'home',work/'tmp',refs,S/'cal']:
    f.mkdir(parents=True,exist_ok=True)
os.environ.update(ESO_RUN=str(work),ESO_PREFIX=str(prefix),BD_OIFITS=str(refs))
targets=[r for r in read(R/'h206_recipe_associations.csv') if r['night']==night]
assert len(targets)==11 and all(int(r['n_raw'])==1 for r in targets)
keys={r['raw'] for r in targets}
cal0=[r for r in read(R/'h206_cal_source.csv') if r['raw'] in keys]
assign=[r for r in read(R/'h206_recipe_masters.csv') if r['raw'] in keys]
before=[r for r in read(R/'dependenciesh206.csv') if r['night']==night]
assert all('complete="false" mode="Raw2Raw"' in r['details'] for r in read(R/'scienceh206.csv') if r['raw'] in keys)
assert set(r['category'] for r in assign)=={'DISP_MODEL','DIODE_POSITION','STATIC_PARAM','DIAMETER_CAT'}
eop='M.GRAVITY.2026-01-27T09:58:00.133'
assert {r['selected'] for r in read(R/'h206_recipe_masters.csv') if r['category']=='EOP_PARAM'}=={eop}
for fn in ('verify_raw.py','run_recipe.py','replay.py','process.py','cache.py','compact.py',
           'scienceh206.csv','calibrationsh206.csv','h206_recipe_associations.csv','h206_recipe_parameters.csv'):
    if (out/fn).is_file():assert sha(out/fn)==sha(R/fn)
    else:shutil.copy2(R/fn,out/fn)
sys.path.insert(0,str(out))
import replay as b
assert b.D==out and b.BASE==work
inv=b.inventory(tag)
rawcal={r['product']:r['category'] for r in before if r['category'] in
       ['DARK_RAW','WAVE_RAW','WAVESC_RAW','FLAT_RAW','P2VM_RAW','WAVE_PARAM','DISP_MODEL','DIODE_POSITION','STATIC_PARAM']}
rawcal[eop]='EOP_PARAM'
assert len(rawcal)==21 and all(inv[k]['category']==v for k,v in rawcal.items()),rawcal
src={k for a in targets for k in [a['raw'],a['sky']] if k}
def fetch(ids,expand):
    for k in sorted(ids):
        p=b.path_for(k)
        if p.with_suffix('.fits').exists() and not b.complete(p):
            q=next(r for r in read(out/'verifiedh206.csv') if r['id']==k)
            assert sha(p.with_suffix('.fits'))==q['fits_sha256']
            continue
        if k.startswith('M.'):
            shared=S/'cal'/p.name
            with (S/'cal'/('lock_'+k)).open('a') as f:
                fcntl.flock(f,fcntl.LOCK_EX)
                if b.complete(shared):
                    link(shared,p);link(shared.with_suffix('.hdr'),p.with_suffix('.hdr'))
                else:
                    b.get(k,tag);b.check_one(k,p)
                    link(p,shared);link(p.with_suffix('.hdr'),shared.with_suffix('.hdr'))
        else:b.get(k,tag)
        assert b.complete(p)
        print('checked length',k,p.stat().st_size,flush=True)
    b.scan(tag,list(ids),expand)
    chk={r['id']:r for r in read(out/'verifiedh206.csv')}
    assert all(chk[k]['type']==inv[k]['category'] and int(chk[k]['checksums'])==int(chk[k]['hdu']) for k in ids)
    return [chk[k] for k in sorted(ids)]
def cal():
    checks=fetch(rawcal,True)
    save(out/'calibration_checks.csv',checks)
    tab=[]
    for k,v in sorted(rawcal.items()):
        h=fits.getheader(b.path_for(k).with_suffix('.fits'))
        r=dict(id=k,type=v,obs=h.get('DATE-OBS',''),dit=h.get('ESO DET2 SEQ1 DIT',''),
               tpl=h.get('ESO TPL START',''),code=h.get('ESO DPR TYPE',''),mode=h.get('ESO INS SPEC RES',''),
               polar=h.get('ESO INS POLA MODE',''),object=h.get('OBJECT',''),file=h.get('ORIGFILE',''))
        if k.startswith('GRAVI'):
            assert k.startswith('GRAVI.'+isoyear)
            print(r,flush=True)
        tab.append(r)
    save(out/'calibration_meta.csv',tab)
def phase3():
    # Download comparison products only after checking exact product ID.
    # Archive prefixes supply the original header digest for every file.
    index={int(r['id']):r for r in read(R/'hd206_prefixes.csv')}
    rows=[]
    for t in targets:
        ix=int(t['reference'].split('_')[-1]);info=index[ix]
        assert info['night']==night and info['raw']==t['raw']+'.fits' and info['pol']=='COMBINED'
        name=info['product'];assert re.fullmatch('ADP[0-9T.:-]+',name)
        p=refs/(str(ix)+'.fits')
        url='https://dataportal.eso.org/dataPortal/file/'+name
        if not p.is_file():
            partial=p.with_suffix('.part')
            subprocess.run(['curl','-fsSL','--max-time','300','--connect-timeout','30','--retry','3','-o',str(partial),url],check=True)
            with partial.open('rb') as f:assert hashlib.sha256(f.read(int(info['bytes']))).hexdigest()==info['sha256']
            partial.rename(p)
        with fits.open(p) as f:
            assert f[0].header['ESO PRO REC1 RAW1 NAME'].endswith(info['raw'])
            ch=[h for h in f if 'CHECKSUM' in h.header]
            assert ch and all(h.verify_checksum()==1 and h.verify_datasum()==1 for h in ch)
            assert 'VISDATA' in f['OI_VIS',10].columns.names
        rows.append(dict(night=night,ix=t['ix'],raw=t['raw'],reference=t['reference'],url=url,
                         sha256=sha(p),headers=len(ch),bytes=p.stat().st_size))
        print('Phase 3',rows[-1],flush=True)
    save(out/'phase3_checks.csv',rows)
def prepare():
    save(out/'archive_checks.csv',fetch(src,False))
def help_recipe():
    exe=prefix/'bin'/'esorex'
    for kind in ['gravity_p2vm','gravity_dark']:
        r=subprocess.run([str(exe),'--recipe-dir='+str(prefix/'lib'/'esopipes-plugins'/'gravity-1.9.7'),
                       '--help',kind],cwd=work/'run',env=dict(os.environ,HOME=str(work/'home')),capture_output=True,text=True)
        fp=out/(kind+'.txt');fp.write_text(r.stdout+'\n'+r.stderr)
        print(kind,r.returncode,len(r.stdout),r.stderr[-125:],flush=True)
if __name__=='__main__':
    if mode=='cal':cal()
    elif mode=='help':help_recipe()
    elif mode=='products':phase3()
    elif mode=='exposures':prepare()
    else:
        import master19
        if mode=='master':master19.build(sys.modules[__name__])
        else:master19.apply(sys.modules[__name__],list(map(int,subset)))

