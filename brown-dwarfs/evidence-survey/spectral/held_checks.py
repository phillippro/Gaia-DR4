"""Quality, response and weak-line ablation for withheld spectral segments."""
from basis_gls import *
def main():
    a=read(F/'test_velocities.csv')
    rows=[];visits=[]
    for k in range(1,4):
        lab='SpBlind'+str(k)
        tests=[r for r in a if int(r['fold'])==k]
        valid=[r for r in tests if r['status']=='ok']
        coord=col(valid,'coordinate')
        response=col([r for r in valid if r['gain']],'gain')
        weak=[(int(r['h']),int(r['ix'])) for r in valid if float(r['total'])>=2.]
        z,u=combine(lab,True,weak)
        g,t,y,C=supplied('seg'+lab)
        d,T,Y,A=supplied('segSpNo'+str(k))
        _,tt,yy,B=supplied('segSpline')
        H=np.isin(t,T)
        assert np.allclose(T,t[H]) and np.allclose(tt,t)
        cov=np.column_stack([col(u,'c%02d'%j) for j in range(len(u))])
        D=col(u,'velocity')-y
        delta=D-D[H].mean()
        ref=(y-yy)-(y-yy)[H].mean()
        n=len(y);M=np.eye(n)-H.astype(float)/H.sum()
        s=np.sqrt((M@C@M.T).diagonal())
        new=np.sqrt((M@cov@M.T).diagonal())
        J=np.eye(n)[~H]@M
        val=np.linalg.eigvalsh(J@C@J.T)
        row=dict(fold=k,ntrain=H.sum(),nreserved=(~H).sum(),total=len(tests),solver=len(valid),
                 coordinate=np.max(abs(coord-1.)),injected=len(response),rejected=len(valid)-len(response),
                 weak=len(weak),min_cov=val.min(),max_cov=val.max(),dRV=np.max(abs(delta)),
                 dSD=np.max(abs(new-s)),dRV_sd=np.max(abs(delta)/s),dvs_all=max(abs(ref[~H])),
                 train_update=max(abs(y[H]-y[H].mean()-Y)))
        for name,v in zip(['min','q10','median','q90','max'],np.percentile(response,[0,10,50,90,100])):row[name]=v
        print(k,len(tests),len(valid),weak,row['dRV'],row['dSD'],row['dRV_sd'],row['train_update'],flush=True)
        rows.append(row)
        for j in np.flatnonzero(~H):
            visits.append(dict(fold=k,date=g[j]['date'],bjd=t[j],n=u[j]['n'],
              reserved=y[j]-y[H].mean(),se=s[j],vs_full=ref[j],no_weak=delta[j],no_weak_se=new[j]))
    assert len(visits)==len(set(r['date'] for r in visits))==22
    save(F.parents[1]/'results/cd_held_quality.csv',rows)
    save(F.parents[1]/'results/cd_held_shifts.csv',visits)
if __name__=='__main__':main()
