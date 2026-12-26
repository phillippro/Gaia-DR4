"""Optional, uses the original user-supplied compressed ExoFit package in place."""
from study import *
sys.path.insert(0,str(ROOT/'optional'))
from open_exofit import EXO_SHA
import exo_fit as ex
from target_checks import shape,DAYS

def confirm():
    s=tau_star()
    dr=Epochs(ROOT/'mirror/esa_tau.csv')
    g=s.a.copy()
    g['time']=EPOCH+Y*g.year_offset
    close(dr.h,s.X)
    close([ex.EPOCH,ex.P],[EPOCH,DAYS])
    q=table('tau_checks').query("model=='visits' and fit=='base'").set_index('method')
    f=table('tau_visits').query("fit=='base'")
    values=[];visits=[];tracks=[]
    for m,key in enumerate(METHODS):
        bias=s.corr(coefs(m,'visits')[0])/1000.
        def prepare(mask):
            base,_,_,reductions=dr.reduce(mask)
            return ex.make_data(g,dr.h@base+reductions[key]-bias,key)
        d=prepare(None)
        v0,v,r0,r=ex.fit(d)
        info,model,params=ex.physical(d,v)
        dat=ex.scan_series_data(model,params,'gaia')[0]
        ex.close(dat.residual,r)
        cp=ex.astrometry_figure_data(model,params,draws=0,show_draws=False,scan_lines=True)
        assert len(cp.epochs)==len(cp.tracks)==1
        sky=cp.epochs[0];orbit=cp.tracks[0][2]
        ex.close((sky.fitted*g[['east','north']].values).sum(1),dat.model)
        ex.close(sky.al_residual,r)
        cv=np.empty((len(g),2))
        for gg in np.unique(s.g):
            keep=s.g!=gg
            _,_,a,b=ex.fit(prepare(keep),keep)
            cv[~keep]=np.column_stack([a[~keep],b[~keep]])
        # ExoFit columns are N, E, N, E for cos and sin.
        z=ex.basis(d.x)@shape()[[1,0,3,2]]
        H=ex.design(d.x,EPOCH)
        T=np.column_stack([H,z])
        alpha=np.linalg.lstsq(T,d.y,rcond=None)[0][-1]*1000.
        e=f[f.method==key]
        assert list(e.transit_id)==list(g.transit_id)
        mtx=np.c_[r0,r0-r,r,cv]*1000.
        target=e[['residual_5','orbit_385','residual_9','held_5','held_9']].values
        delta=np.max(abs(mtx-target))
        ex.close(mtx,target,.0001)
        ex.close([info['alpha']*1000.,alpha],[q.loc[key].alpha,q.loc[key].signed_radius],.0001)
        values.append(dict(method=key,source_sha256=EXO_SHA,n=len(g),groups=len(np.unique(s.g)),
              parallax5_mas=v0[2],parallax9_mas=v[2],scale_uas=alpha,cv5_uas=rms(cv[:,0])*1000,
              cv9_uas=rms(cv[:,1])*1000,comparison_max_uas=delta,**info))
        visits.append(pd.DataFrame(dict(method=key,transit_id=g.transit_id,group=g.group,year=2017.5+g.year_offset,
             phase=(g.year_offset*Y/DAYS)%1.,fitted_e=sky.fitted[:,0],fitted_n=sky.fitted[:,1],
             observed_al=dat.observed,model_al=dat.model,oc=r,base_oc=r0,visible=r0-r,
             held_5p=cv[:,0],held_orbit=cv[:,1])))
        tracks.append(pd.DataFrame(dict(method=key,east=orbit[:,0],north=orbit[:,1])))
    store_table('exofit_summary',values)
    store_table('exofit_visits',pd.concat(visits,ignore_index=True))
    store_table('exofit_tracks',pd.concat(tracks,ignore_index=True))
    print(pd.DataFrame(values).drop(columns=['source_sha256']).round(8).to_string(index=False))
if __name__=='__main__':confirm()

