"""Field intercepts and periodograms. One pass per public DataLink packet.

Projection of signed AL residuals after removal of the ordinary five parameters.
Missing and insufficient data stay in the audit. No clipping of large offsets.
"""
from paths import *
import io,json,sys
from astrometry import source_ids,bright,vmap,st,table_map,coefficients
from field_select import bin_g
from simulation import GRID
from scipy.stats import binomtest,binom

def band(x):
    return np.select([central(x),window(x)],['central','shoulder'],'other')
def periodogram(X,Y0,B):
    Q=st.project(X)
    y=Y0-Q@(Q.T@Y0)
    A=B-Q@(Q.T@B)
    U,T=np.linalg.qr(A)
    keep=np.min(abs(T.diagonal(axis1=1,axis2=2)),axis=1)>1.e-9
    power=np.sum((U.transpose(0,2,1)@y)**2,axis=1)/np.sum(y*y,axis=0)
    power[~keep]=-np.inf
    assert np.isfinite(power.max(0)).all()
    return GRID[np.argmax(power,axis=0)],np.max(power,axis=0),np.mean(y*y,axis=0)**.5

def estimate(X,g,t,Y0):
    y=st.residual(X,Y0)
    c=st.residual(X,np.ones(len(X)))
    b=(c@y)/(c@c)
    res=y-c[:,None]*b
    groups,ig=np.unique(g,return_inverse=True)
    G=np.eye(len(groups))[ig]
    # Standard error from the regression score summed within time groups.
    se=np.linalg.norm(G.T@(c[:,None]*res)/(c@c),axis=0)*np.sqrt(len(groups)*(len(X)-1)/((len(groups)-1)*(len(X)-6)))
    theta=2*np.pi/GRID[:,None]*t
    B=np.stack([v*X[:,j] for v in [np.cos(theta),np.sin(theta)] for j in (0,1)],axis=-1)
    f,p,s=periodogram(X,Y0,B)
    f1,p1,s1=periodogram(np.c_[X,np.ones(len(X))],Y0,B)
    return dict(offset=b,offset_se=se,peak=f,power=p,rms=s,fit_peak=f1,fit_power=p1,fit_rms=s1)

def single(sid,blob,filename):
    row=bright().loc[sid]
    plx=float(row.parallax) if np.isfinite(row.parallax) else 0.
    rv=vmap().get(sid,np.nan)
    rv=rv if np.isfinite(rv) else 0.
    d=st.Epochs(io.BytesIO(blob),sid,plx=plx,rv=rv)
    v=len(d.time);ng=len(np.unique(d.groups)) if v else 0
    ccd=int(d.mask.sum())
    status=dict(source_id=sid,missing_features=False,batch=filename,G=row.phot_g_mean_mag,color=row.bp_rp,lon=row.ecl_lon,lat=row.ecl_lat,
                ruwe=row.ruwe,rv=rv,plx=plx,transits=d.raw,visits=v,groups=ng,ccd=ccd,
                f_gate=(d.gate[d.mask]==4).mean() if ccd else np.nan,f_sat=d.sat[d.mask].mean() if ccd else np.nan)
    if v<20 or ng<10 or np.linalg.matrix_rank(np.c_[d.h,np.ones(v)])<6:
        return dict(**status,status='insufficient'),[],None
    m=d.reduce()[-1]
    y=np.column_stack([m[key] for key in st.METHODS])*1.e3
    assert np.isfinite(y).all()
    result=estimate(d.h,d.groups,d.time*Y,y)
    info=pd.DataFrame(d.h,columns=['east','north','mu_e','mu_n','pf'])
    info['transit_id']=d.ids;info['source_id']=sid;info['group']=d.groups;info['year_offset']=d.time
    info['fov']=d.fov;info['row']=d.row;info['ccd']=d.mask.sum(1)
    for j,key in enumerate(st.METHODS):info[key]=y[:,j]
    valid=Gzone(row.phot_g_mean_mag) and status['f_gate']>=.95 and np.isfinite(row.bp_rp)
    if valid:
        meta=d.d.copy()
        meta['fov']=d.fov;meta['row']=d.row;meta['year_offset']=d.time
        # If any ancillary variable is absent, retain the uncalibrated comparison.
        valid=bool(np.isfinite(meta[['ac_rate','zeta','g_mag']].to_numpy()).all())
        if not valid:status['missing_features']=True
    if valid:
        Z=st.visit_features(meta,row.phot_g_mean_mag)
        H=st.star_features(row.phot_g_mean_mag,row.bp_rp)
        for name in ['old','visits']:
            adjusted=y.copy()
            for j,key in enumerate(st.METHODS):
                beta,n=coefficients(sid,j,name)
                assert n==58
                corr=beta[:4]@H+Z@beta[4:]
                info[key+'_'+name]=corr
                adjusted[:,j]-=corr
            a=estimate(d.h,d.groups,d.time*Y,adjusted)
            result.update({name+'_'+k:a[k] for k in ['offset','peak','power','rms']})
    records=[dict(source_id=sid,eligible=valid,method=key,**{k:r[j] for k,r in result.items()}) for j,key in enumerate(st.METHODS)]
    return dict(**status,status='ok'),records,info

def process(partial=False):
    req=json.loads((OUT/'field_requests.json').read_text())
    records=[];summary=[];times=[]
    for name,u in req.items():
        f=RAW/name
        if partial and (not f.exists() or not f.read_bytes().endswith(b'\n')):continue
        ids=source_ids(u)
        try:data=table_map(f.read_bytes(),ids)
        except ValueError as err:
            print('Check',name,str(err))
            if partial:continue
            raise
        for sid in ids:
            info,z,d=single(sid,data[sid],name)
            summary.append(info)
            records.extend(z)
            if d is not None:times.append(d)
        print(name,len(summary),len(records)//2)
    s=pd.DataFrame(summary)
    assert s.source_id.is_unique
    s['band']=bin_g(s.G)
    a=pd.DataFrame(records)
    x=a.merge(s,on='source_id',validate='many_to_one')
    if not partial:
        assert len(x)==2*(s.status=='ok').sum()
        assert set(s.source_id)==set(out('field_frame').query('selected').source_id) and len(s)==535
        save('field_coverage',s,16);save('field_measurements',a,16)
        save('field_visits',pd.concat(times,ignore_index=True),17)
    else:
        x.to_csv(TMP/'pre_field.tsv',sep='\t',index=False)
    return x

def summarize(x,partial=False):
    counts=[]
    for (m,b),t in x.groupby(['method','band']):
        vals=np.sort(t.offset)
        n=len(vals)
        # Distribution-free interval for the population median under independent draws.
        j=max(0,int(binom.ppf(.025,n,.5))-1)
        counts.append(dict(method=m,band=b,n=n,negative=(vals<0).sum(),mean=np.mean(vals),median=np.median(vals),
                           lo=vals[j],hi=vals[-1-j],iqr=np.subtract(*np.quantile(vals,[.75,.25])),
                           ccd4=np.median(t.f_gate),sat=np.median(t.f_sat),annual=central(t.peak).sum(),
                           after=central(t.fit_peak).sum(),outside=(~window(t.peak)).sum()))
    q=pd.DataFrame(counts)
    print(q[q.method=='median'][['band','n','negative','median','lo','hi','annual','after']].round(2).to_string(index=False))
    if partial:return
    save('field_summary',q)
    aligned=[];comp=[]
    for m,part in x.groupby('method'):
        sel=q[q.method==m].set_index('band')
        stars=out('orientation')
        stars['band']=bin_g(stars.G)
        stars['predicted']=stars.band.map(sel['median'])
        stars['agree']=(-stars.cos_minus*stars.predicted)>0
        stars['method']=m
        aligned.append(stars[['source_id','method','run','middle','band','G','cos_minus','predicted','agree']])
        for run,a in stars.groupby('run'):
            for sample,ss in [('all',a),('external',a[a.external]),('strict',a[a.strict_sample])]:
                for name,t in [('all',ss),('bright',ss[ss.G<4]),('faint',ss[ss.G>=4])]+list(ss.groupby('band')):
                    for mid,sub in t.groupby('middle'):
                        n=len(sub);k=int(sub.agree.sum())
                        comp.append(dict(method=m,run=run,sample=sample,group=name,middle=mid,n=n,agree=k,
                                  p=binomtest(k,n).pvalue,cos_median=np.median(-np.sign(sub.predicted)*sub.cos_minus)))
    save('field_predictions',pd.concat(aligned,ignore_index=True));save('field_agreement',comp)
    rows=[]
    test=x[x.eligible].assign(inside_colour=lambda t: Czone(t.color))
    for (m,c),s in test.groupby(['method','inside_colour']):
        for name in ['raw','old','visits','fit']:
            pre='' if name=='raw' else name+'_'
            d=s.rms-s[pre+'rms']
            item=dict(method=m,inside_colour=bool(c),model=name,n=len(s),annual=central(s[pre+'peak']).sum(),
                      shoulder=(~central(s[pre+'peak'])&window(s[pre+'peak'])).sum(),
                      gain_median=np.median(d),improved=(d>0).sum(),rms=np.median(s[pre+'rms']))
            if name!='fit':item['residual_bias']=np.median(s[pre+'offset'])
            rows.append(item)
    save('field_correction',rows)
if __name__=='__main__':
    partial='--partial' in sys.argv
    summarize(process(partial),partial)

