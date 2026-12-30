"""Associate locally regenerated 2019 masters with public science frames."""
import os,sys,time,re,json,hashlib,subprocess
from pathlib import Path
import numpy as np
from astropy.io import fits
def digest(path):
    # Compute the ESO digest over data records including padding. Do not
    # rely exclusively on the legacy header string for a match.
    m=hashlib.md5()
    with fits.open(path,memmap=True) as f,open(path,'rb') as fp:
        checks=0;hdu_count=len(f)
        for h in f:
            info=h.fileinfo()
            if 'CHECKSUM' in h.header:
                assert h.verify_checksum()==1 and h.verify_datasum()==1
                checks+=1
            fp.seek(info['datLoc']);n=info['datSpan']
            while n:
                b=fp.read(min(1280000,n));assert b
                n-=len(b);m.update(b)
    return m.hexdigest(),checks,hdu_count
def run(c,label,recipe,items):
    work=c.work/'run'/label;work.mkdir(exist_ok=True)
    go=work/'successful.json'
    lines=[str(c.b.path_for(k).with_suffix('.fits'))+' '+v for k,v in items]
    sof=work/'association.sof'
    cmd=[str(c.prefix/'bin'/'esorex'),'--recipe-dir='+str(c.prefix/'lib/esopipes-plugins/gravity-1.9.7'),
         '--suppress-prefix=TRUE','--output-dir='+str(work),'--log-level=info','--msg-level=warning',
         recipe,'--static-name=TRUE',str(sof)]
    inp='\n'.join(lines)+'\n'
    meta=dict(command=cmd,sof=inp)
    if not go.exists():
        sof.write_text(inp)
        with open(work/'messages.log','w') as f:
            p=subprocess.run(cmd,cwd=work,env=dict(os.environ,HOME=str(c.work/'home'),TMPDIR=str(c.work/'tmp'),
                                  TZ='UTC',LC_ALL='C'),stdout=f,stderr=subprocess.STDOUT)
        if p.returncode:
            print((work/'messages.log').read_text()[-1700:]);p.check_returncode()
        assert '[ ERROR' not in (work/'esorex.log').read_text()
        assert 'Recipe operation(s) took' in (work/'esorex.log').read_text()
        go.write_text(json.dumps(meta,indent=2))
    else:assert meta==json.loads(go.read_text())
    out={}
    for p in sorted(work.glob('*.fits')):
        h=fits.getheader(p);kind=h.get('ESO PRO CATG')
        if kind not in ('DARK','P2VM','WAVE','BAD','FLAT'):continue
        md5,checks,hdu_count=digest(p)
        assert kind not in out and h.get('ESO PRO REC1 PIPE ID')=='gravity/1.9.7'
        assert h.get('ESO PRO REC1 ID')==recipe
        assert checks>0 or md5==h.get('DATAMD5','').lower()
        entry=dict(id='generated_'+label+'_'+kind,type=kind,origin='local',recipe=recipe,
               parent=label,filename=str(p.relative_to(c.work)),fits_sha256=c.sha(p),uncompressed=p.stat().st_size,
               eso_datamd5=h.get('DATAMD5',''),md5_data=md5,checksums=checks,hdu=hdu_count)
        out[kind]=entry
        print(label,kind,p.name,md5,checks,flush=True)
    return out
def build(c):
    records=c.read(c.out/'calibration_meta.csv')
    checked=c.read(c.out/'calibration_checks.csv')
    assert {r['id'] for r in records}==set(c.rawcal)
    for r in checked:assert c.sha(c.b.path_for(r['id']).with_suffix('.fits'))==r['fits_sha256']
    obs=[r for r in records if r['type']=='FLAT_RAW']
    assert len(obs)==4 and len({r['tpl'] for r in obs})==1
    first=obs[0]['tpl']
    types=['DARK_RAW','FLAT_RAW','WAVE_RAW','WAVESC_RAW','P2VM_RAW']
    plan=[r for r in records if r['tpl']==first and r['type'] in types]
    assert [sum(x['type']==t for x in plan) for t in types]==[1,4,1,1,6],plan
    items=[(x['id'],x['type']) for x in plan]
    items.extend((k,v) for k,v in c.rawcal.items() if v=='WAVE_PARAM')
    assert len(items)==14
    p2vm=run(c,'internal','gravity_p2vm',items)
    assert set(p2vm)=={'DARK','P2VM','WAVE','BAD','FLAT'},p2vm
    generated=list(p2vm.values())
    darks={}
    for dit in [1,60]:
        available=[r for r in records if r['type']=='DARK_RAW' and abs(float(r['dit'])-dit)<.001]
        assert len(available)==1,available
        r=available[0]
        a=run(c,'dark'+str(dit),'gravity_dark',[(r['id'],'DARK_RAW')])
        darks[dit]=a['DARK'];generated.append(a['DARK'])
    c.save(c.out/'generated.csv',generated)
    manual=[];log=[]
    source={r['id']:r for r in checked+generated}
    lookup={(r['reference'],r['category']):r['selected'] for r in c.assign}
    for r in c.cal0:
        name=r['archived_name'];type0=r['category'];ref=r['reference']
        if type0=='DIAMETER_CAT':continue
        if type0=='DARK':
            length=float(re.search(r'DIT([0-9]+\.[0-9]+)',name).group(1))
            chosen=darks[length]['id']
        elif type0 in p2vm:chosen=p2vm[type0]['id']
        elif type0=='EOP_PARAM':chosen=c.eop
        else:chosen=lookup[ref,type0]
        v=source[chosen];assert v['type']==type0
        row=dict(**r,selected=chosen)
        manual.append(row)
        log.append(dict(**row,origin=v.get('origin','archive'),sha256=v['fits_sha256'],current_md5=v['md5_data'],
               header_md5=v['eso_datamd5'],equal=int(bool(r['archived_md5']) and r['archived_md5']==v['md5_data'])))
    assert len(manual)==9*len(c.targets)
    c.save(c.out/'h206_recipe_masters.csv',manual)
    c.save(c.out/'association_check.csv',log)
    for r in generated:
        c.b.record(c.out/('verified'+c.tag+'.csv'),'id',r)
def apply(c,only):
    import run_recipe,compact
    generated={r['id']:r for r in c.read(c.out/'generated.csv')}
    assert len(generated)==7
    original=run_recipe.path_for
    def path_for(k):
        if k not in generated:return original(k)
        f=c.work/generated[k]['filename']
        assert f.suffix=='.fits' and c.sha(f)==generated[k]['fits_sha256']
        return f.with_suffix('.part')
    run_recipe.path_for=path_for
    # compact.compare checks that the wavelength grid and the baseline
    # order match exactly. A changed calibration grid is reported here
    # instead of silently resampling one set to match the other.
    def compare(d,q):
        path=c.refs/(q['reference'].split('_')[-1]+'.fits')
        x=d/q['vis']
        assert c.sha(x)==q['vis_sha']
        with fits.open(x,memmap=False) as f,fits.open(path,memmap=False) as g:
            a=f['OI_VIS',10].data;b=g['OI_VIS',10].data
            assert len(a)==len(b) and np.array_equal(a['STA_INDEX'],b['STA_INDEX'])
            u=f['OI_WAVELENGTH',10].data['EFF_WAVE'].astype(float)
            v=g['OI_WAVELENGTH',10].data['EFF_WAVE'].astype(float)
            assert u.shape==v.shape
            w0=np.max(abs(u-v)/np.abs(v))
            x,y=a['VISDATA'],b['VISDATA']
            ok=(~a['FLAG'])&(~b['FLAG'])&np.isfinite(x+y)&(abs(y)>0)
            n=int(ok.sum())
            r=dict(n_archive=n,wave_fraction=w0,wave_same=int(np.array_equal(u,v)),
                   unlike_flags=np.count_nonzero(a['FLAG']!=b['FLAG']),delta_mjd=max(abs(a['MJD']-b['MJD'])),
                   delta_u=max(abs(a['UCOORD']-b['UCOORD'])),delta_v=max(abs(a['VCOORD']-b['VCOORD'])))
            if n:
                r.update(rel_norm=np.linalg.norm(x[ok]-y[ok])/np.linalg.norm(y[ok]),
                         phase_rms=np.sqrt(np.mean(np.angle(x[ok]/y[ok])**2)),ratio_med=np.median(abs(x[ok]/y[ok])))
        return r
    compact.compare=compare
    valid={r['raw']:r for r in c.read(c.out/'phase3_checks.csv')}
    sel=[int(t['ix']) for t in c.targets]
    if only:
        assert set(only)<=set(sel)
        sel=only
    for i in sel:
        target=next(a for a in c.targets if int(a['ix'])==i)
        p=c.refs/(target['reference'].split('_')[-1]+'.fits')
        assert c.sha(p)==valid[target['raw']]['sha256']
        c.b.process(c.tag,[i],reclaim=True)
        q,t=c.b.verified(c.tag,i)
        fn=t['label']+'.npz'
        c.link(c.out/'integrations'/fn,c.R/'integrations'/fn)

