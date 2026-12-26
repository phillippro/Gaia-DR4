"""An independent magnitude-only prediction of the signed AL amplitude.

The fitted intercepts of separate field stars are the only training labels.
For an examined orbital solution use neither the orbital information nor
any target residuals to make the prediction. See Magnitude_plan.md.
"""
import numpy as np
import pandas as pd
from paths import out,save,central
import astrometry as ast
from kepler import design,constants

K=(21,11,41)
METHODS=['median','weighted']

class Pool:
    def __init__(self):
        archive=out('field_coverage').query("status=='ok'").set_index('source_id')
        z=out('field_measurements').pivot(index='source_id',columns='method',values='offset')
        self.f=archive.join(z,how='inner').sort_index()
        assert len(self.f)==471 and np.isfinite(self.f[['G']+METHODS]).all().all()
        self.G=self.f.G.to_numpy()
        self.ids=self.f.index.to_numpy()
        self.offset=self.f[METHODS].to_numpy()
        self.is_bright=self.G<3.81
    def estimate(self,sid,G):
        keep=self.ids!=sid
        ix=np.argsort(np.where(keep,abs(self.G-G),np.inf),kind='stable')
        global_offset=np.median(self.offset[self.is_bright&keep],axis=0)
        for k in K:
            j=ix[:k]
            assert keep[j].all()
            pred=np.median(self.offset[j],axis=0)
            info=dict(k=k,G=G,source_id=sid,G_min=self.G[j].min(),G_max=self.G[j].max(),
                      inside=self.G[j].min()<=G<=self.G[j].max())
            yield info,pred,global_offset

def amplitude(measured,pred,fixed):
    return dict(measured=measured,prediction=pred,flat=fixed,error=pred-measured,
                gain_abs=abs(measured)-abs(pred-measured),gain_vs_flat=abs(fixed-measured)-abs(pred-measured))

def check_field(pool):
    rows=[]
    for sid,r in pool.f.iterrows():
        for info,pred,flat in pool.estimate(sid,r.G):
            for i,method in enumerate(METHODS):
                rows.append(dict(**info,method=method,band=r.band,**amplitude(r[method],pred[i],flat[i])))
    return save('magnitude_field',rows,16)

def deleted(s,orbit):
    """Columns are the two reductions, fixed catalog track, and unit constant.

    Forecast errors for a predetermined shift combine linearly. Refit on the
    training CCD subset first via the corresponding fold of the star object.
    """
    X=s.X
    errors=np.empty((len(X),4))
    for i,k in enumerate(np.unique(s.g)):
        keep=s.g!=k
        y=np.column_stack([s.fold[i],orbit,np.ones(len(X))])
        b,_,rank,_=np.linalg.lstsq(X[keep],y[keep],rcond=None)
        assert rank==5
        errors[~keep]=y[~keep]-X[~keep]@b
    return errors

def rms(z):return np.sqrt(np.mean(z*z))

def check_orbits(pool):
    results=[]
    roster=out('orientation').set_index('source_id')
    cases=out('projection_checks').set_index(['sample','label'])
    for sample,name,score in [('family','oa_elements','orientation_scores'),('case','orbits','named_astrometry')]:
        ref=out(score).query("model=='raw' and nuisance=='five' and mode=='frozen'").set_index(['label','method'])
        for i,r in enumerate(out(name).itertuples()):
            sid=r.source_id
            assert sid not in pool.f.index
            s=ast.load_star(sid,r.HIP,refresh=True)
            G=s.st.G
            v=design(s,r)@constants(r)
            a=deleted(s,v)
            center=central(r.P)
            if sample=='family':
                f=roster.loc[sid]
                meta=dict(run=f.run,external=f.external,strict=f.strict_sample,
                          primary=f.run=='supp' and G<3.81 and center)
            else:
                meta=dict(run='case',external=False,strict=False,primary=False)
            b,_,rank,_=np.linalg.lstsq(np.c_[s.X,np.ones(len(v))],np.c_[s.y,v],rcond=None)
            offset=b[-1,-1]
            assert rank==6
            np.testing.assert_allclose(offset,cases.loc[(sample,r.label),'equivalent_AL_offset'],atol=.0001)
            for j,method in enumerate(METHODS):
                base=rms(a[:,j])
                gain=base-rms(a[:,j]-a[:,2])
                check=ref.loc[(r.label,method)]
                np.testing.assert_allclose([base,gain],[check.base,check.gain_fixed],atol=.0002)
                for info,pred,flat in pool.estimate(sid,G):
                    p=pred[j]
                    y=a[:,j]-p*a[:,3]
                    z=y-a[:,2]
                    if i==0 and info['k']==21:
                        np.testing.assert_allclose(z,ast.held(s,j,s.y[:,j]-p-v,s.X),atol=1.e-5)
                    results.append(dict(**info,sample=sample,label=r.label,method=method,central=center,
                        **meta,**amplitude(b[-1,j],p,flat[j]),catalog=offset,catalog_error=p-offset,
                        catalog_gain=abs(flat[j]-offset)-abs(p-offset),raw_base=base,raw_gain=gain,
                        corrected_base=rms(y),base_gain=base-rms(y),corrected_gain=rms(y)-rms(z)))
            if i%40==0:print(sample,i,flush=True)
    return save('magnitude_orbits',results,16)

def summarize(field,orbits):
    rows=[]
    for (method,k),d in field.groupby(['method','k']):
        extra=orbits[(orbits.method==method)&(orbits.k==k)]
        a=extra[extra['sample']=='family']
        b=a[a.primary]
        x=a[(a.run=='supp')&a.central]
        groups={'field_bright':d[d.G<3.81],'field_all':d}
        groups.update({'field_'+band:g for band,g in d.groupby('band')})
        groups.update(primary=b,external=b[b.external],strict=b[b.strict],under=b[b.G<2.81],
                      range=b[b.G>=2.81],shoulder=a[(a.run=='supp')&(~a.central)&(a.G<3.81)],
                      edge=x[(x.G>=3.81)&(x.G<4)],faint=x[x.G>=4])
        for label,g in groups.items():
            assert len(g)
            row=dict(method=method,k=k,sample=label,n=len(g),in_span=g.inside.sum(),
                     median=g.measured.median(),predicted=g.prediction.median(),
                     bias=g.error.median(),med_abs=abs(g.error).median(),
                     zero_abs=abs(g.measured).median(),flat_abs=abs(g.measured-g.flat).median(),
                     better_zero=(g.gain_abs>0).sum(),better_flat=(g.gain_vs_flat>0).sum())
            if 'catalog' in g:
                row.update(catalog=g.catalog.median(),bias_cat=g.catalog_error.median(),
                   med_abs_cat=abs(g.catalog_error).median(),flat_abs_cat=abs(g.catalog-g.flat).median(),
                   better_cat=(g.catalog_gain>0).sum(),base_gain=g.base_gain.median(),base_better=(g.base_gain>0).sum(),
                   before=g.raw_gain.median(),after=g.corrected_gain.median(),
                   positive_raw=(g.raw_gain>0).sum(),positive_after=(g.corrected_gain>0).sum())
            rows.append(row)
    z=save('magnitude_summary',rows,15)
    print(z.query("method=='median' and k==21").round(1).to_string(index=False))
    print(z.query("sample=='primary'").round(1).to_string(index=False))

def run():
    pool=Pool()
    summarize(check_field(pool),check_orbits(pool))
if __name__=='__main__':run()
