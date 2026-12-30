"""Run gravity_vis separately for each DUAL_SCI_RAW exposure.
An ASTROREDUCED file is requested before the DITs are averaged. Calibration
and sky assignments are those of the Phase 3 recipe for the source file.
Use a scratch directory, with a separate working directory per exposure.
"""
from verify_raw import *
import time,datetime,json
def reduction(tag,ix,prune=False,alt_sky=False):
    plan=rows(recipe(tag,'associations'))
    q=next(r for r in plan if r['hd']==tag and int(r['ix'])==ix)
    raw=q['raw'];ref=q['reference'];sky=q['sky']
    if alt_sky:
        assert tag=='206' and ix==0 and not sky
        sky=next(a['sky'] for a in plan if a['hd']=='206' and a['ix']=='5')
    suffix='_sky' if alt_sky else ''
    output=BASE/'run'/('obs'+tag+'_'+str(ix)+suffix);output.mkdir(parents=True,exist_ok=True)
    journal=D/('products'+tag+suffix+'.csv')
    old={r['raw']:r for r in rows(journal)} if journal.exists() else {}
    if raw in old and (output/old[raw]['astro']).exists():
        if fingerprint(output/old[raw]['astro'])!=old[raw]['astro_sha']:raise ValueError('Modified product')
        print('checked',raw,flush=True)
        return
    cat0=q.get('category','DUAL_SCI_RAW')
    viscat=cat0.replace('_RAW','_VIS')
    items=[(raw,cat0)]+([(sky,'DUAL_SKY_RAW')] if sky else [])
    cal=[r for r in rows(recipe(tag,'masters')) if r['raw']==raw and r['category']!='DIAMETER_CAT']
    assert len(cal)==(8 if cat0=='DUAL_CAL_RAW' else 9)
    items+=[(r['selected'],r['category']) for r in cal]
    inv=inventory(tag)
    vf=D/('verified'+tag+'.csv')
    oldlog=rows(vf) if vf.exists() else []
    todo={k:path_for(k) for k,cat in items}
    for k,p in todo.items():
        if not complete(p):
            if not p.with_suffix('.fits').exists():raise FileNotFoundError('Archive transfer incomplete: '+k)
            prior=next(r for r in oldlog if r['id']==k)
            assert fingerprint(p.with_suffix('.fits'))==prior['fits_sha256']
    flen={r['id']:int(r['uncompressed']) for r in oldlog}
    need=sum(flen.get(k,int(inv[k]['bytes'])*3) for k,p in todo.items() if not p.with_suffix('.fits').exists())
    resume=os.environ.get('ESO_RESUME_PRODUCT')==raw
    if resume:assert need==0
    if not resume and shutil.disk_usage(output).free<need+1.2e9:raise ValueError('Insufficient free space to run '+raw)
    print('preparing',raw,ix,'sky',sky,'expansion MB',int(need/1.e6),flush=True)
    if not resume:scan(tag,list(todo),True)
    else:
        for k,v in todo.items():assert fingerprint(v.with_suffix('.fits'))==next(r['fits_sha256'] for r in oldlog if r['id']==k)
    verified={r['id']:r for r in rows(D/('verified'+tag+'.csv'))}
    links=[]
    for k,c in items:
        path=todo[k].with_suffix('.fits')
        assert verified[k]['type']==c
        assert path.stat().st_size==int(verified[k]['uncompressed'])
        links.append(str(path)+' '+c)
    if os.environ.get('ESO_THIN')=='yes':
        # Compressed raws are disposable once uncompressed versions have
        # been verified independently and their provenance recorded.
        from cache import retire
        zipped=[k for k,c in items if k.startswith('GRAVI.') and complete(todo[k])]
        if zipped:retire(tag,zipped,True)
    sof=output/'one.sof'
    if resume:assert sof.read_text().splitlines()==links
    else:sof.write_text('\n'.join(links)+'\n')
    prefix=Path(os.environ.get('ESO_PREFIX',BASE/'local'))
    exe=prefix/'bin'/'esorex'
    env=dict(os.environ,HOME=str(BASE/'home'),TMPDIR=str(BASE/'tmp'),OMP_NUM_THREADS='1',
             DYLD_FALLBACK_LIBRARY_PATH=str(prefix/'lib')+':/usr/lib:/usr/local/lib',LC_ALL='C',TZ='UTC')
    params={r['key']:r['value'] for r in rows(recipe(tag,'parameters')) if r['reference']==ref}
    assert params['astro-file']=='false' and params['static-name']=='true'
    params['astro-file']='true'
    # This derived parameter is imported from P2VM by gravi_pfits.c.
    assert params.pop('extra-pixel-ft')=='true'
    args=[str(exe),'--recipe-dir='+str(prefix/'lib'/'esopipes-plugins'/'gravity-1.9.7'),'--output-dir='+str(output),'--suppress-prefix=TRUE',
          '--log-level=info','--msg-level=warning','gravity_vis']
    args+=['--'+k+'='+v for k,v in params.items()]+[str(sof)]
    if resume:
        assert json.loads((output/'invocation.json').read_text())==args
        logfile=(output/'esorex.log').read_text()
        assert 'Recipe operation(s) took' in logfile and 'products created' in logfile
        assert '[ ERROR' not in logfile
        t=(output/'invocation.json').stat().st_mtime
        for product in output.glob('*.fits'):
            assert 'Created product '+product.name in logfile
            with fits.open(product,memmap=True) as fitslist:
                assert all(x.verify_checksum()==1 and x.verify_datasum()==1 for x in fitslist if 'CHECKSUM' in x.header)
                assert any('CHECKSUM' in x.header for x in fitslist)
    else:
        (output/'invocation.json').write_text(json.dumps(args,indent=1))
        t=time.time()
        with open(output/'output.log','w') as f:
            print('reducing',raw,flush=True)
            result=subprocess.run(args,env=env,stdout=f,stderr=subprocess.STDOUT,cwd=output)
        if result.returncode:
            print((output/'output.log').read_text()[-950:]);result.check_returncode()
    files={}
    for p in output.glob('*.fits'):
        assert p.stat().st_mtime>=t-1.
        h=fits.getheader(p);c=h.get('ESO PRO CATG','')
        if c not in ('ASTROREDUCED',viscat):continue
        assert c not in files
        files[c]=p
    astro=files['ASTROREDUCED'];vis=files[viscat]
    with fits.open(astro) as hd:
        h=hd[0].header
        assert h['ESO PRO REC1 PIPE ID']==q['pipeline']
        ext=[a for a in hd if a.name=='OI_VIS' and a.header['EXTVER'] in [10,11,12]]
        assert len(ext) in (1,2)
        assert h['ESO PRO REC1 RAW1 NAME'].endswith(raw+'.fits')
        ndit=len(ext[0].data)//6
        assert ndit>0 and ndit*6==len(ext[0].data)
        nw=ext[0].header['NAXIS2']
        r=dict(q,sky=sky,astro=astro.name,astro_sha=fingerprint(astro),astro_bytes=astro.stat().st_size,
            vis=vis.name,vis_sha=fingerprint(vis),vis_bytes=vis.stat().st_size,ndit=ndit,npol=len(ext),
            nchan=ext[0].data['VISDATA'].shape[-1],elapsed=round(time.time()-t,1),
            matched_cal=sum(int(verified[a['selected']]['eso_datamd5']==a['archived_md5'] and a['archived_md5']!='') for a in cal),
            mode='separate',calibrations=len(cal))
    record(journal,'raw',r,True)
    print('finished',raw,ndit,r['nchan'],r['elapsed'],flush=True)
    if prune:todo[raw].with_suffix('.fits').unlink()
if __name__=='__main__':
    a=argparse.ArgumentParser()
    a.add_argument('target',choices=['206','4747','cd','206c','gl']);a.add_argument('index',type=int,nargs='+')
    a.add_argument('--prune-uncompressed-science',action='store_true')
    a.add_argument('--alternate-sky',action='store_true')
    opt=a.parse_args()
    for i in opt.index:reduction(opt.target,i,opt.prune_uncompressed_science,opt.alternate_sky)

