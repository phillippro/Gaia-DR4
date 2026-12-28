"""Color and mixed-saturation sensitivity checks on the original bright stars."""
import json, io, sys
from urllib.parse import urlparse, parse_qs
from select_sample import BASE, ROOT, DATA, read, save, digest, np, pd
from detector_pairs import order_stat, BANDS
sys.path.insert(0,str(BASE))
sys.path.insert(0,str(BASE.parent/'independent_validation'/'epoch'))
from data import Epochs, array, median, TAU
from bright_archive import table_map
from astrometry import epoch
from orbit_check import rowargs, prediction, cosine

def ccd_color(d):
    u=array(d.d.colour_factor_al)
    prior=d.d.nu_eff_error.to_numpy()
    assert np.isfinite(u[d.mask]).all() and np.all(prior==prior[0]) and prior[0]>0.
    return u,float(prior[0])

def orientation():
    base=read(BASE/'out/orientation.tsv').set_index('source_id')
    scans=read(BASE/'out/scans.tsv')
    tau=read(BASE/'out/orbits.tsv').query("label=='Tau Ceti'").iloc[0]
    assert tau.source_id==TAU
    rows=[]
    for sid in sorted(set(base.index)|{TAU}):
        d=epoch(sid)
        g=scans[scans.source_id==sid]
        assert list(d.ids)==list(g.transit_id)
        color,err=ccd_color(d)
        factor=median(color,d.mask)
        X=np.column_stack([d.h,factor])
        if sid==TAU:
            y=prediction(d.time,d.h,*rowargs(tau))
            band,run,center='tau','K26',True
        else:
            y=g.template.values
            z=base.loc[sid]
            band,run,center='bright' if z.G<3.81 else ('edge' if z.G<4 else '4-6'),z.run,z.middle
        c0=cosine(d.h,y)
        ref=.7841 if sid==TAU else base.loc[sid,'cos_minus']
        assert abs(c0-ref)<(5.1e-5 if sid==TAU else 1.e-8)
        c1=cosine(X,y)
        rows.append(dict(source_id=sid,run=run,band=band,center=center,C=c0,C_color=c1,
                         change=c1-c0,prior=err,per_sigma_uas=1.e3*err*np.std(factor)))
    a=pd.DataFrame(rows)
    assert len(a)==148
    save('colour_orbits',a)
    print(a[a.center].groupby(['run','band']).C_color.agg(['size','min','median',lambda v:(v>0).sum()]))
    print('max delta C',a.change.abs().max())

def mixed(d,residual):
    m=d.mask
    mixed=((m&d.sat).any(axis=1)&(m&~d.sat).any(axis=1))
    n_mix=int(mixed.sum())
    frac=d.sat[m].mean()
    info=dict(nmix=n_mix,nccd=int(m.sum()),nsat=int(d.sat[m].sum()))
    if n_mix<10 or not .05<=frac<=.95:return info
    # Remove one arbitrary shift for each transit, even for an off-center image.
    # Cell effects can be linearly redundant. Only the residualized saturation
    # column must be estimable. No trimming or weights are used.
    ix,k=np.where(m)
    cells=np.column_stack([d.fov[ix],d.row[ix],k,d.gate[m]])
    _,key=np.unique(cells,axis=0,return_inverse=True)
    Z=np.eye(key.max()+1)[key]
    phase=2.*np.pi*array(d.d.sub_pixel_coord)[m]
    A=np.column_stack([d.sat[m],residual[m]*1.e3])
    count=m.sum(1)
    def remove_mean(B):
        sums=np.zeros((len(count),B.shape[1]))
        np.add.at(sums,ix,B)
        return B-sums[ix,:]/count[ix,None]
    a=remove_mean(A)
    for name,mat in [('saturation',Z),('subpixel',np.c_[Z,np.sin(phase),np.cos(phase)])]:
        h=remove_mean(mat)
        b=np.linalg.lstsq(h,a,rcond=1.e-10)[0]
        x,y=(a-h@b).T
        assert x@x>1.e-6
        info[name]=x@y/(x@x)
        # Confirm with an explicit joint solve for the flagged-minus-unflagged contrast.
        coef=np.linalg.lstsq(np.c_[h,a[:,0]],a[:,1],rcond=1.e-10)[0]
        np.testing.assert_allclose(coef[-1],info[name],atol=1.e-5)
    return info

def fit_field(d):
    c,err=ccd_color(d)
    m=d.mask
    _,res,_,v=d.reduce()
    y=v['median']*1.e3
    H=np.c_[d.h,np.ones(len(y))]
    u=median(c,m)
    X=np.c_[H,u]
    assert np.linalg.matrix_rank(X)==7
    b0=np.linalg.lstsq(H,y,rcond=None)[0]
    b1=np.linalg.lstsq(X,y,rcond=None)[0]
    # Use residuals in mas to keep the color coefficient in inverse microns.
    # A five-term subtraction cannot change the fitted intercept on the raw CCDs.
    H=np.c_[d.x[m],np.ones(m.sum())]/d.err[m,None]
    z=res[m]/d.err[m]
    B=np.c_[H,c[m]/d.err[m]]
    B=np.vstack([B,np.r_[np.zeros(6),1./err]])
    model=np.linalg.lstsq(B,np.r_[z,0.],rcond=None)[0]
    raw=np.linalg.lstsq(H,z,rcond=None)[0]
    return dict(visit=b0[5],free=b1[5],delta_visit=b1[5]-b0[5],derivative=b1[6]/1.e3,
                prior=err,ccd=raw[5]*1.e3,with_prior=model[5]*1.e3,
                delta_ccd=(model[5]-raw[5])*1.e3,posterior_shift=model[6],**mixed(d,res))

def field():
    stars=read(BASE/'out/field_coverage.tsv').query("status=='ok'").set_index('source_id')
    checks=read(DATA/'pairs.tsv').query("method=='median'").set_index('source_id')
    rows=[]
    for name,url in json.loads((BASE/'out/field_requests.json').read_text()).items():
        ids=parse_qs(urlparse(url).query)['ID'][0].split(',')
        packet=table_map((BASE/'raw'/name).read_bytes(),ids)
        for sid in ids:
            if sid not in stars.index:continue
            m=stars.loc[sid]
            d=Epochs(io.BytesIO(packet[sid]),sid,plx=m.plx,rv=m.rv)
            r=fit_field(d)
            assert abs(r['visit']-checks.loc[sid].raw_constant)<1.e-5
            rows.append(dict(source_id=sid,G=m.G,band=m.band,**r))
    a=pd.DataFrame(rows)
    assert len(a)==471 and a.source_id.is_unique
    save('colour_field',a)
    rows=[]
    for b in BANDS+['all4to6','allbright','all']:
        t=a if b=='all' else a[a.G<4] if b=='allbright' else a[a.G>=4] if b=='all4to6' else a[a.band==b]
        for key in ['visit','free','delta_visit','ccd','with_prior','delta_ccd','saturation','subpixel']:
            y=t[key].dropna()
            if not len(y): continue
            lo,hi=order_stat(y)
            rows.append(dict(band=b,chosen=len(t),flagged=t.nsat.sum(),ccds=t.nccd.sum(),quantity=key,
                  n=len(y),negative=(y<0).sum(),median=y.median(),lo=lo,hi=hi,med_abs=y.abs().median()))
    t=pd.DataFrame(rows)
    save('colour_summary',t)
    print(t[(t.band=='range')|((t.band=='all') & t.quantity.isin(['saturation','subpixel']))].round(3).to_string(index=False))

if __name__=='__main__':
    h,n=(ROOT/'Colour.sha256').read_text().split()
    assert digest(ROOT/n)==h
    orientation()
    field()
