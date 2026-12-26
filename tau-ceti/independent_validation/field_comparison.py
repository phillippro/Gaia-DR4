"""Compare the same Hipparcos--Gaia endpoint statistic using the same Gaia reduction."""
from study import *
from target_checks import motion,one_csv
from calibrate import foldbeta

def run():
    p=original()
    a=table('field_stars',I)
    L=table('field_map',I)
    assert len(a)==80 and a.source_id.nunique()==80
    ids={s.sid:i for i,s in enumerate(p.stars)}
    assert TAU not in set(a.source_id)
    lab=table('catalogue_rotations',I)
    rot=lab[lab.endpoint=='Gaia'].iloc[0]
    w=rot[['rx','ry','rz']].to_numpy(float)
    tar=table('endpoint_refits')
    ct=meta('catalogue')
    rows=[]
    names=['catalog','raw','old','visits']
    for r in a.itertuples():
        i=ids[r.source_id]
        hip=np.array([getattr(r,'hip_'+key) for key in motion.KEYS])
        ga=np.array([getattr(r,'gaia_'+key) for key in motion.KEYS])
        J=L[L.source_id==r.source_id].set_index('parameter').loc[BASIS,HKEYS+ZKEYS].to_numpy()
        g=motion.Source(ga,np.eye(5),2017.5)
        d=motion.rotation(ga)@w
        for mi,m in enumerate(METHODS):
            raw=np.array([getattr(r,m+'_'+k) for k in BASIS])
            for name in names:
                if name=='catalog':v=ga
                else:
                    tr=p.train[p.train!=i]
                    b=fit(p,mi,name,tr,[i])
                    if name=='visits':
                        s=p.stars[i]
                        close(s.corr(b),row_model_field(s,mi))
                    B=raw-J@b
                    v=g.shift(np.r_[B[:2],B[4]-ga[2],B[2:4]-ga[3:]]).v
                vec=motion.residual(hip,v,26.25,r.rv)[2:4]
                for frame,sc in [('none',0.),('catalogue',1.)]:
                    z=vec-sc*d
                    rows.append(dict(source_id=r.source_id,hip_id=r.hip_id,method=m,model=name,frame=frame,
                        split=r.split,screened=bool(p.s.screened[i]),east=z[0],north=z[1],norm=np.linalg.norm(z),
                        shifts_reference=sc,d_e=d[0],d_n=d[1]))
    t=pd.DataFrame(rows)
    store_table('endpoint_field',t)
    report=[]
    for (m,name,frame),v in t.groupby(['method','model','frame']):
        if name=='catalog':r=np.array([ct['G_E'],ct['G_N']])
        else:
            row=tar[(tar.method==m)&(tar.model==name)&(tar.fit=='base')].iloc[0]
            r=np.array([row.east,row.north])
        if frame=='catalogue':r-=np.array([rot.field_e,rot.field_n])
        for key,z in [('all',v),('test',v[v.split=='test']),('screened',v[v.screened])]:
            report.append(dict(method=m,model=name,frame=frame,sample=key,n=len(z),target=np.linalg.norm(r),
                  east=r[0],north=r[1],median=np.median(z.norm),median_e=np.median(z.east),median_n=np.median(z.north),
                  at_least=int((z.norm>=np.linalg.norm(r)).sum()),at_least_N=int((abs(z.north)>=abs(r[1])).sum())))
    result=pd.DataFrame(report)
    store_table('endpoint_ranks',result)
    known=result.query("model=='catalog' and sample=='all' and frame=='catalogue'")
    assert (known.at_least==50).all()
    print(result.query("sample=='all' and model in ['catalog','visits']").round(4).to_string(index=False))

def row_model_field(s,m):
    cfg=meta('calibration',I)
    f=s.a.copy()
    f['G']=s.st.G
    f['color']=s.st.color
    return np.array([bias(r,cfg,METHODS[m]) for r in f.to_dict('records')])
if __name__=='__main__':run()
