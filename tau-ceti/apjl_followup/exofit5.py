"""Optional replication on K26's five sources using the user's ExoFit.zip.

Only published circular periods are held fixed. No external codes or source archive
are distributed here. The original two small interface scripts are project files.
"""
from paths import *
import astrometry as ast
import tempfile,shutil,sys,os
import kepler
MASS={'Tau Ceti':.812,'Delta Pav':.904,'Beta Hyi':.953,'Tabit':.946,'Rana':.937}
def load_adapter(scratch):
    for p in ['open_exofit.py','exo_fit.py']:
        shutil.copy2(UP/'optional'/p,scratch/p)
    os.environ['NUMBA_CACHE_DIR']=str(scratch/'numba')
    sys.path.insert(0,str(scratch))
    import exo_fit
    from open_exofit import EXO_SHA
    return exo_fit,EXO_SHA
def calculate(ex,stamp):
    fits=out('named_astrometry').query("mode=='frozen' and nuisance=='five'").set_index(['label','method','model'])
    pt=out('gaia_residuals').query("nuisance=='five'").set_index(['label','method','model']).sort_index()
    values=[];points=[];tracks=[]
    for r in out('orbits').query("origin=='Kervella A.8'").itertuples():
        assert r.e==0 and r.t0==0
        sid=r.source_id
        ex.MSTAR=MASS[r.label]
        d=ast.epoch(sid)
        s=ast.load_star(sid,r.HIP,refresh=True)
        assert list(s.a.transit_id.astype(str))==list(d.ids.astype(str))
        g=s.a.assign(time=d.time*Y+EPOCH)
        for m,key in enumerate(ex.METHODS):
            for k in ['raw','old','visits']:
                pred=s.corr(ast.coefficients(sid,m,k)[0])/1000.
                def build(mask=None):
                    base,_,_,res=d.reduce(mask)
                    return ex.make_data(g,d.h@base+res[key]-pred,key)
                data=build()
                p5,p9,r5,r9=ex.fit(data,p=r.P)
                exact,model,b=ex.physical(data,p9,p=r.P)
                ref=ex.scan_series_data(model,b,'gaia')[0]
                ex.close(ref.residual,r9)
                fig=ex.astrometry_figure_data(model,b,draws=0,show_draws=False,scan_lines=True)
                sky=fig.epochs[0]
                orbit=fig.tracks[0][2]
                ex.close((sky.fitted*g[['east','north']].values).sum(1),ref.model)
                cv=np.zeros((len(g),2))
                for j in np.unique(s.g):
                    keep=s.g!=j
                    base,fit,left,right=ex.fit(build(keep),keep,p=r.P)
                    cv[~keep]=np.c_[left[~keep],right[~keep]]
                tag=(r.label,key,k)
                record=fits.loc[tag]
                old=pt.loc[tag]
                assert list(old.transit_id.astype(str))==list(d.ids.astype(str))
                comp=np.c_[r5,r5-r9,cv]*1000.
                diff=np.max(abs(comp-old[['res','free','cv0','cv_free']].to_numpy()))
                ex.close(comp,old[['res','free','cv0','cv_free']].to_numpy(),atol=1.e-4)
                ex.close([record.base,record.free,record.axis_free_uas],[ex.rms(cv[:,0])*1000.,ex.rms(cv[:,1])*1000.,1000.*exact['alpha']],atol=1.e-4)
                hdr=dict(label=r.label,source_id=sid,method=key,model=k)
                values.append(dict(**hdr,archive_sha256=stamp,P=r.P,n=len(g),groups=len(np.unique(s.g)),
                         plx5=p5[2],plx9=p9[2],alpha=exact['alpha'],inc=exact['incl'],node=exact['node'],
                         phase=exact['phase_star'],K=exact['implied_K'],max_diff_uas=diff,
                         cv5=ex.rms(cv[:,0])*1000.,cv9=ex.rms(cv[:,1])*1000.))
                points.append(pd.DataFrame(dict(**hdr,transit_id=d.ids,year=2017.5+d.time,group=s.g,
                       east=sky.fitted[:,0],north=sky.fitted[:,1],five=r5,orbit=r5-r9,residual=r9,
                       held_five=cv[:,0],held_nine=cv[:,1])))
                tracks.append(pd.DataFrame(dict(**hdr,east=orbit[:,0],north=orbit[:,1])))
        print(r.label,'passed',flush=True)
    assert len(values)==30
    q=save('exofit_fits',values,16)
    save('exofit_points',pd.concat(points,ignore_index=True),16)
    save('exofit_tracks',pd.concat(tracks,ignore_index=True),16)
    print(q[q.model=='visits'][['label','method','alpha','K','cv5','cv9','max_diff_uas']].to_string(index=False))
if __name__=='__main__':
    with tempfile.TemporaryDirectory(dir=TMP) as work:
        calculate(*load_adapter(Path(work)))
