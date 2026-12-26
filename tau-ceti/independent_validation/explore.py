"""Build the standalone browser from full-precision numerical products."""
from study import *
import base64
def create():
    t=table('comparison_stars');v=table('comparison_visits')
    sp=np.load(O/'display_spectra.npz')
    power=sp['power'];z=sp['indices'];indices={(a,m):i for i,(a,m) in enumerate(z)}
    assert len(t)==len(indices)==len(sp['power'])
    fields=['transit_id','year','group','fov','row','raw','bias','resid5','held_raw','held_old','held_visits','capped_bias','held_capped']
    a={}
    for (sid,m),r in v.groupby(['source_id','method']):
        f=r[fields].copy()
        f['year']=f.year.round(6)
        for k in fields[5:]:f[k]=f[k].round(3)
        a[sid,m]=f.values.tolist()
    labels={8102:'τ Ceti',27321:'β Pictoris',86263:'ξ Serpentis',56647:'υ Leonis',40526:'β Cancri',17847:'Atlas',
            73199:'RR Ursae Minoris'}
    out=[]
    mcols=['n_train','visits','groups','ccd','field_fit','field_adopted','mean_bias','annual','visit_contrast',
           'cv_raw','cv_old','cv_visits','cv_capped','peak_raw','peak_old','peak_visits','peak_capped']
    def value(q):
        if pd.isna(q):return ''
        return round(q,5) if isinstance(q,float) else q
    for sid,g in t.groupby('source_id',sort=False):
        assert set(g.method)==set(METHODS)
        b=g.iloc[0]
        rec={k:value(b[k]) for k in ['batch','source_id','hip_id','HD','SpType','side','tier','evidence','G','color']}
        rec['label']=labels.get(int(b.hip_id),'HIP '+str(int(b.hip_id)))
        for key in METHODS:
            x=g[g.method==key].iloc[0]
            w={k:value(x[k]) for k in mcols}
            w['scans']=a[sid,key]
            assert len(w['scans'])==x.visits
            w['spectra']=base64.b64encode(power[indices[sid,key]].astype('<u2').tobytes()).decode('ascii')
            rec[key]=w
        out.append(rec)
    data=dict(stars=out,days=sp['days'].round(7).tolist(),columns=fields)
    compact=json.dumps(data,ensure_ascii=False,separators=(',',':'),default=lambda x:x.item(),allow_nan=False)
    text=(ROOT/'inspector.html').read_text().replace('/*DATA*/null',compact.replace('<','\\u003c'))
    (ROOT/'Explore.html').write_text(text)
    print('Viewer',len(out),'stars',len(v)//2,'visits',(ROOT/'Explore.html').stat().st_size,'bytes')
if __name__=='__main__':create()

