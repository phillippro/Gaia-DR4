"""Verify the small, externally trained correction against every applicable visit.

Use the earlier project's original standard-library implementation as an
independent arithmetic check on the fitted design in this study.
"""
from paths import *
import astrometry as ast
import correct
import io,json

def compare(sid,d,g,c,frame,source,model,records,export,target):
    a=frame.reset_index(drop=True).copy()
    assert list(d.ids.astype(str))==list(a.transit_id) and len(a)>0
    a['G']=g;a['color']=c
    for k in ['ac_rate','zeta','g_mag']:a[k]=d.d[k].to_numpy()
    cols=['source_id','transit_id','group','G','color','year_offset','fov','row','ac_rate','zeta','g_mag',
          'east','north','mu_e','mu_n','pf','median','weighted']
    a=a[cols]
    rows=a.to_dict('records')
    X=a[['east','north','mu_e','mu_n','pf']].values
    proj=lambda x:x-X@np.linalg.lstsq(X,x,rcond=None)[0]
    for j,method in enumerate(['median','weighted']):
        pred=np.array([float(correct.correct(r,model,method)['bias_uas']) for r in rows])
        k=method+'_visits'
        ref=frame[k].values
        if not np.isfinite(ref).all():
            # The nearby-star examples that are absent from the OA interval.
            assert source=='census' and sid in ast.PRIOR
            H=ast.st.star_features(g,c)
            Z=ast.st.visit_features(a,g)
            beta,n=ast.coefficients(sid,j,'visits')
            ref=beta[:4]@H+Z@beta[4:]
        diff=abs(pred-ref).max()
        assert diff<1.e-7,(sid,method,diff)
        z=target[(target.source_id==sid)&(target.method==method)]
        test=np.nan
        for name,q in z.groupby('label'):
            b=q.set_index('transit_id').loc[a.transit_id]
            error=max(np.max(abs(proj(pred)-b.correction.values)),np.max(abs(proj(a[method].values-pred)-b.res.values)))
            assert error<1.e-6,(name,method,error)
            test=max(0. if np.isnan(test) else test,error)
        records.append(dict(source_id=sid,sample=source,method=method,n=len(a),G=g,color=c,
                         ntrain=57 if sid in model['training_source_ids'] else 58,
                         visit_error_uas=diff,projected_error_uas=test))
    if sid==PILOTS['Tau Ceti'][2]:export.append(a)

def main():
    model=correct.read_model(correct.MODEL)
    assert len(model['training_source_ids'])==len(model['omissions'])==58
    data=out('gaia_residuals').query("nuisance=='five' and model=='visits'")
    stats=out('epoch_statistics').set_index('source_id')
    scans=out('scans')
    case_ids=set(data.source_id)
    rows=[];tau=[]
    for sid,g in scans.groupby('source_id'):
        if sid not in case_ids and not g.median_visits.notna().any():continue
        z=stats.loc[sid]
        compare(sid,ast.epoch(sid),z.G,z.color,g,'census',model,rows,tau,data)
    assert len(tau)==1 and len(tau[0])==59
    field_visits=out('field_visits')
    stats=out('field_coverage').set_index('source_id')
    field_ids=set(field_visits[field_visits.median_visits.notna()].source_id)
    assert len(field_ids)==139 and case_ids.isdisjoint(field_ids)
    for name,u in json.loads((OUT/'field_requests.json').read_text()).items():
        ids=ast.source_ids(u)
        if not field_ids.intersection(ids):continue
        blobs=ast.table_map((RAW/name).read_bytes(),ids)
        for sid in ids:
            if sid not in field_ids:continue
            x=stats.loc[sid]
            d=ast.st.Epochs(io.BytesIO(blobs[sid]),sid,plx=x.plx,rv=x.rv)
            compare(sid,d,x.G,x.color,field_visits[field_visits.source_id==sid],'field',model,rows,tau,data)
    a=save('transfer_checks',rows,16)
    save('tau_visits',tau[0],17)
    print(a.groupby(['sample','method']).agg(stars=('source_id','nunique'),visits=('n','sum'),
                       max_delta=('visit_error_uas','max'),max_residual=('projected_error_uas','max')))
if __name__=='__main__':main()
