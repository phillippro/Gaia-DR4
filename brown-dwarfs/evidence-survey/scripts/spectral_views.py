"""Condensed independent sensitivity tests. Repeated reductions share spectra."""
from summary_views import *
def gl():
    p=cat(G,'sensitivity_*.csv')
    assert len(p)==16*2*12
    k=p.groupby(['design','series','n','extra','season'],as_index=False).agg(
        logbf=('lnBF','mean'),f0=('f0','mean'),M50=('m50','mean'),run1=('lnBF','min'),run2=('lnBF','max'),
        min_ess=('ess','min'),max_quad=('quad_diff','max'))
    k['spread']=k.run2-k.run1
    save('gl_spectra_only',k)
    a=cat(T,'gl_leave_*.csv')
    save('gl_published_only',a[a.leave=='all'])
    repeats=[]
    for i in range(16):
        q=dataframe(G/('repeat_%02d.csv'%i))
        for (x,y),r in q.groupby(['e1','e2']):
            row=dict(i=i,source=r.calibration.iloc[0],band=i%2,first=x,second=y,span=r.days.mean(),injected=r.inject.mean(),
                 n=len(r),median=r.approx.median(),lo=r.approx.quantile(.16),hi=r.approx.quantile(.84),velocity=r.velocity.median())
            repeats.append(row)
    save('gl_repeats',repeats)
    spectral=[]
    for t in range(60):
        x=dataframe(G/('joint_%02d.csv'%t))
        x['design']=t
        spectral.append(x)
    s=pd.concat(spectral)
    per=[];response=[]
    for i in (0,1,36,39,42,45,48,51,54,57):
        b=i if i<2 else (i-36)//3%2
        j=18+i*2 if i<2 else i+1
        width={0:0.,1:0.,36:.75,42:1.25,48:1.8,54:2.4}[i-3*b if i>1 else i]
        a,r,t=(s[s.design==h].sort_values('epoch').reset_index(drop=True) for h in (i,j,j+1))
        assert np.allclose(r.unshifted,a['shift'],atol=1.e-4) and np.allclose(t.unshifted,a['shift'],atol=1.e-4)
        recovered=.5*(r.recovered-t.recovered)
        sym=.5*(r.recovered+t.recovered)
        for e in range(9):
            x=a.iloc[e]
            per.append(dict(band=b,design=i,lowpass_kms=width,epoch=e,mjd=x.mjd,common=x.common,formal=x.err,
                    delta=x.drel,formal_delta=x.err_rel,delta_nom=x.nom_rel,response=recovered[e]/.4,
                    even=sym[e],pos=r.recovered[e],neg=t.recovered[e]))
        for split,mask in [('spring',a.epoch<7),('October',a.epoch>=7),('all',a.epoch>=0)]:
            x=recovered[mask]
            response.append(dict(band=b,design=i,lowpass_kms=width,group=split,n=len(x),v=.4,median=x.median(),
               response=x.median()/.4,scatter=x.std(),even=np.median(abs(sym[mask])),cross=np.median(abs(r['cross'][mask]-t['cross'][mask]))/.8))
    save('gl_transfer',response);save('gl_extraction',per)
    full=[]
    dfn=pd.DataFrame(per)
    for b in [0,1]:
        x=dfn[(dfn.band==b)&(dfn.epoch<7)]
        by=x.groupby('lowpass_kms').response.median()
        assert np.allclose(np.diff(by.to_numpy())<0,True)
        target=np.interp(1.,by.values[::-1],by.index.values[::-1])
        for e in range(9):
            a=dfn[(dfn.band==b)&(dfn.epoch==e)].sort_values('lowpass_kms')
            value=lambda k:np.interp(target,a.lowpass_kms,a[k])
            base=s[(s.design==b)&(s.epoch==e)].iloc[0]
            jack=s[(s.design.between(24+6*b,29+6*b))&(s.epoch==e)]
            alt=s[(s.design.isin([b,11+2*b,10+4*b,16+b]))&(s.epoch==e)]
            full.append(dict(band=b,epoch=e,mjd=a.mjd.iloc[0],filter=target,common_linear_interp=value('common'),
                   response_interp=value('response'),split_linear_interp=value('delta'),rel_expected=value('delta_nom'),
                   unfiltered=base.common,formal=base.err,segment_jackknife=np.sqrt(5)*np.std(jack.common),
                   cal_min=alt.common.min(),cal_max=alt.common.max()))
    save('gl_epochs',full)
def cd():
    r=cat(S,'alternative_*.csv');a=cat(S,'alt_params_*.csv')
    assert (r.kind=='E').sum()==24
    o=[]
    for (series,control),t in r.groupby(['series','control']):
        q=t[t.kind=='E']
        assert len(q)==2
        f=dict(series=series,control=control,n=int(q.n_rv.iloc[0]),ln_v_null=q.dlnz.mean(),
            min=q.dlnz.min(),max=q.dlnz.max(),added=q.change.mean(),ess=q.ess.min())
        pars=a[(a.series==series)&(a.control==control)]
        for k,v in pars.groupby('property'):
            for j in [16,50,84]:f[k+str(j)]=v['q%d'%j].mean()
        o.append(f)
    save('cd_spectra',o)
    a=dataframe(S/'control_results.csv')
    z=a[(a.against=='null')&(a.model=='E')]
    assert len(z)>10
    save('cd_scan',z)
    t=dataframe(S/'future_rv.csv')
    q=t[(t.model=='E')&(t.plan=='archive6')]
    assert len(q)==6
    save('cd_held_out',q)
    x=dataframe(S/'future_validation.csv')
    assert 'null' in x.other.unique()
    save('cd_plans',x[x.other.isin(['null','annual','CC','EC'])])
if __name__=='__main__':gl();cd()
