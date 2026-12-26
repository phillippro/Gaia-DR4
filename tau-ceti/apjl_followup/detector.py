"""What is measured within a transit? Absolute AL biases cancel by design."""
from astrometry import *
from data import table
from scipy.linalg import lstsq
from scipy.stats import t as tdist
def ccd(sid):
    x=epoch(sid)
    im=table(RAW/('image_'+sid+'.raw'),sid).loc[x.ids]
    assert np.array_equal(im.ccd_row,x.row)
    assert np.array_equal(array(im.gates),x.gate,equal_nan=True)
    flags=np.stack([vector(s) for s in im.ccd_proc_flags]).astype(int)
    assert flags.shape[1]==20
    clips=(flags[:,11:]>>3)&7
    i,j=np.where(x.mask)
    sat=x.sat[i,j]
    assert np.array_equal(clips[i,j]>0,sat)
    na,nc=[array(col).astype(int) for col in (im.n_samp_al,im.n_samp_ac)]
    core=np.zeros_like(na)
    asym=np.zeros_like(core,dtype=float)
    for k,v in enumerate(im.af19_samples):
        vals=vector(v)
        assert len(vals)==na[k]@nc[k]
        grid=np.split(vals,np.cumsum(na[k]*nc[k])[:-1])
        for m in np.nonzero(x.mask[k])[0]:
            Z=grid[m].reshape(na[k,m],nc[k,m])
            assert np.isfinite(Z).all() and Z.shape==(18,6 if m==0 else 12)
            h=Z>=.98*Z.max()
            core[k,m]=h.sum()
            asym[k,m]=(h[9:].sum()-h[:9].sum())/h.sum()
    _,res,_,_=x.reduce()
    phase=array(x.d.sub_pixel_coord)[i,j]
    record=dict(source_id=sid,transit_id=x.ids[i],group=x.groups[i],af=j+1,row=x.row[i],
        fov=x.fov[i],gate=x.gate[i,j].astype(int),phase=phase,clipped_code=clips[i,j],bit256=sat,
        count98=core[i,j],asymmetry=asym[i,j],residual=res[i,j]*1e3,sigma=x.err[i,j]*1e3)
    a=pd.DataFrame(record)
    assert a.phase.between(0,1).all()
    return a

def within(a,target,spec,group='group'):
    # Within-transit contrasts. Each transit's orbit and pointing cancel.
    phi=a.phase.to_numpy()*2*np.pi
    predictors={'residual':a.residual,target:a[target]}
    y=pd.DataFrame(predictors,index=a.index)
    blocks=a.af.astype(str)
    if spec!='transit':
        if spec in ['focal','focal_phase']:
            blocks=blocks+'_'+a.fov.astype(str)+'_'+a.row.astype(str)
        y=pd.concat([y,pd.get_dummies(blocks,dtype=float,prefix='AF')],axis=1)
        if spec in ['focal_phase','strip_phase']:
            for j in [1,2,3]:
                y['c'+str(j)]=np.cos(j*phi)
                y['s'+str(j)]=np.sin(j*phi)
    d=(y-y.groupby(a.transit_id).transform('mean')).values
    r=d[:,:2]
    if d.shape[1]>2:
        f=d[:,2:]
        b,_,rank,_=lstsq(f,r,cond=1e-9,lapack_driver='gelsy')
        r=r-f@b
    else:rank=0
    u,x=r.T
    norm=x@x
    rec=dict(proxy=target,adjustment=spec,n=len(x),visits=a.transit_id.nunique(),
       groups=a[group].nunique(),rank=rank,within_sd=np.std(x))
    if norm<1.e-8:return rec
    b=(x@u)/norm
    e=u-x*b
    # Block score variance, after eliminating all fixed effects. Finite-G multiplier.
    z=pd.Series(e*x).groupby(a[group].to_numpy()).sum().to_numpy()
    G=len(z)
    se=np.sqrt(G/(G-1)*np.dot(z,z))/norm
    half=tdist.ppf(.975,G-1)*se
    return dict(**rec,slope=b,se=se,lo=b-half,hi=b+half,r2=1-e@e/(u@u))
def main():
    records=[];visit=[];computed=[];allstars=[]
    for row in out('orbits').iloc[:8].itertuples():
        d=ccd(row.source_id)
        print(row.label,len(d),d.clipped_code.value_counts().sort_index().to_dict(),flush=True)
        records.append(dict(label=row.label,source_id=row.source_id,n=len(d),visits=d.transit_id.nunique(),
          G=bright().loc[row.source_id,'phot_g_mean_mag'],n_gate4=(d.gate==4).sum(),n_sat=d.bit256.sum(),
          n_at7=(d.clipped_code==7).sum(),n_distinct=d.groupby('transit_id').clipped_code.nunique().gt(1).sum(),
          core98_mean=d.count98.mean(),core98_sd=d.count98.std(),
          **{'code'+str(j):int((d.clipped_code==j).sum()) for j in range(8)}))
        for acc in ['transit','strip_phase','focal','focal_phase']:
            for target in ['clipped_code','count98','asymmetry']:
                computed.append(dict(label=row.label,**within(d,target,acc)))
        v=d.groupby('transit_id').agg(n=('af','size'),code=('clipped_code','mean'),core=('count98','mean'),
            asym=('asymmetry','mean'),sat=('bit256','mean')).reset_index()
        visit.append(v.assign(label=row.label))
        allstars.append(d.assign(label=row.label))
    save('clipping',records)
    save('clipping_visits',pd.concat(visit,ignore_index=True))
    t=save('detector_contrasts',computed)
    save('ccd_diagnostics',pd.concat(allstars,ignore_index=True),12)
    print(t[(t.adjustment=='focal_phase')&(t.proxy=='clipped_code')][['label','slope','se','lo','hi','r2']].round(3).to_string(index=False))
if __name__=='__main__':main()
