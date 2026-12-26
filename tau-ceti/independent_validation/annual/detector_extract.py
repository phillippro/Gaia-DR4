"""Optional extraction of the differential and field tests from checked epochs."""
from prepare import np,pd,ROOT,D,ROWS,TAU,read,save,digest,json,sys,Path,argparse,pinned
BASIS=['ec','nc','es','ns']

def emit(val,pool):
    from data import Epochs,orbit,solve
    from observations import read_refs
    import fetch
    assert digest(ROOT/'Detector_plan.md')=='c4bfe1f165d63712a7ac6c4419bac0fd55f6b2c7003affeb4a51fbea9b841faa'
    pinned(val)
    parsed=json.loads((D/'metadata.json').read_text())
    pilot=json.loads((val/'inputs.json').read_text())['files']
    work=val/'work'
    inuse={**pool,TAU:Epochs(work/'astro.csv')}
    assert set(inuse)==set(parsed['epoch_sha256'])
    actual={}
    for sid in inuse:
        path=work/('astro.csv' if sid==TAU else 'bright/'+sid+'.csv')
        assert parsed['epoch_sha256'][sid]==digest(path)
    for file,info in pilot.items():
        if file.startswith(('refs/','outer/')) or file in ['neighbors.csv','wide.csv']:
            fetch.verify((work/file).read_bytes(),info)
            actual[file]=digest(work/file)
    near,cohorts=read_refs(work)
    ids=sorted(cohorts['expanded'])
    assert len(ids)==19 and len(actual)>=21
    catalog=pd.concat([pd.read_csv(work/f,dtype={'source_id':str}) for f in ['wide.csv','neighbors.csv']])
    catalog=catalog.drop_duplicates('source_id').set_index('source_id')
    fields=[]
    for sid in ids:
        assert ('refs/'+sid+'.csv') in actual or ('outer/'+sid+'.csv') in actual
        star=near[sid]
        frame=pd.DataFrame(star.h,columns=ROWS)
        frame['source_id']=sid
        frame['transit_id']=star.ids
        frame['year_offset']=star.time
        frame['group']=star.groups
        frame['G']=catalog.loc[sid,'phot_g_mean_mag']
        frame['m4']=np.sum((star.gate==4)&star.mask,axis=1)
        frame['accepted']=star.mask.sum(axis=1)
        frame['saturated']=np.sum(star.mask&star.sat,axis=1)
        for k,y in star.reduce()[-1].items():
            frame[k]=1000.*y
        fields.append(frame)
    save('field',pd.concat(fields,ignore_index=True))
    meta=[]
    out=[]
    for sid,star in inuse.items():
        frame=pd.DataFrame(star.h,columns=ROWS)
        frame['source_id']=sid
        frame['transit_id']=star.ids
        frame['year_offset']=star.time
        frame['group']=star.groups
        mask=star.mask
        beta,r,w,_=star.reduce()
        # One common CCD fit, before forming either difference. Columns
        # give the result of passing each unit waveform through the same fit.
        x=star.x
        a=orbit(star.t,x,385.2)
        U=np.concatenate([a,np.ones_like(a[:,:,:1])],axis=2)
        U-=x@solve(x[mask],U[mask])
        u=np.concatenate([1000*r[:,:,None],U],axis=2)
        counter=np.arange(1,10)
        for tag,L,R,lmin,rmin in [('early_late',counter<=4,counter>=6,3,3),
                                   ('first_rest',counter==1,counter>=2,1,5)]:
            nl=(mask&L).sum(axis=1)
            nr=(mask&R).sum(axis=1)
            use=(nl>=lmin)&(nr>=rmin)
            diff=(mask&L)/np.maximum(nl,1)[:,None]-(mask&R)/np.maximum(nr,1)[:,None]
            product=np.einsum('ij,ijk->ik',diff,u)
            part=frame[use].copy()
            part['contrast']=tag
            part['left']=nl[use]
            part['right']=nr[use]
            part[['difference',*BASIS,'bias']]=product[use]
            out.append(part)
        meta.append(dict(source_id=sid,visits=len(star.ids),samples=mask.sum(),
                 gate4=np.sum((star.gate==4)&mask),saturated=np.sum(mask&star.sat)))
    save('simultaneous',pd.concat(out,ignore_index=True))
    save('detector_counts',meta)
    (D/'field_metadata.json').write_text(json.dumps(dict(plan=digest(ROOT/'Detector_plan.md'),
                                          checked=actual),indent=2)+'\n')
    print(len(inuse),'bright stars,',len(ids),'field stars,',sum(len(x) for x in out),'paired visit measurements.')

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--validation',required=True,type=Path)
    val=p.parse_args().validation.resolve()
    sys.path.insert(0,str(val))
    import bright
    roster=bright.cache(offline=True)
    emit(val,bright.collect(roster,bright.WORK))
