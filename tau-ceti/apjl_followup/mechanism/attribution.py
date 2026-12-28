"""Sensitivity to other, correlated properties of the optics. Exploratory.
Train on the first astrometric map, withhold one physical CCD row across
both telescopes and predict it for the disjoint second set of stars.
"""
from scans import *
from masked import GRID
from scipy.stats import spearmanr, rankdata

def link():
    a=load('replication_cells').query('variant=="main"').set_index('cell').sort_index()
    z=load('pixel_cells').query('stage=="tau_band"').set_index('cell')
    columns=['baseD','capD','capshift','change','base_amp']
    a=a.join(z[columns])
    k=load('threshold_map')
    X=np.c_[np.ones(7),GRID-4.,(GRID-4.)**2]
    add=[]
    for name,g in k.groupby('variant'):
        for key in ['ALwidth','ALspill','ALtailcore','ACwidth']:
            u=g.pivot(index='cell',columns='G',values=key).loc[a.index]
            assert np.allclose(GRID,u.columns)
            b=np.linalg.lstsq(X,u.values.T,rcond=None)[0][-1]
            if np.linalg.norm(b)>1.e-6:
                label=name+'_'+key
                add.append(label)
                a[label]=b
    columns+=add
    a[columns]-=a.groupby(['row','fov'])[columns].transform('mean')
    cols=['baseD','capD','capshift','change','base_amp','ALwidth','ALspill','ALtailcore','ACwidth']+add
    assert len(a)==110 and np.isfinite(a[cols].values).all()
    return a,cols

def rms(y):return np.sqrt(np.mean(np.array(y)**2))
def rho(a,b):return spearmanr(a,b)[0]
def predict(a,cols):
    y0=a.observed.values
    y=a.value.values
    row=a.row.values
    p=np.empty(len(a))
    for r in np.unique(row):
        fit=row!=r
        X=a[cols].values
        beta=np.linalg.lstsq(X[fit],y0[fit],rcond=None)[0]
        p[~fit]=X[~fit]@beta
    return p

def main():
    d,names=link()
    # Simultaneously remove field-specific row and strip means.
    D=pd.get_dummies(d.af+10*d.fov,dtype=float)
    F=pd.get_dummies(d.row+10*d.fov,dtype=float)
    X=np.column_stack([D,F])
    r=d[names+['value','observed']].copy()
    R=r.to_numpy()-X@np.linalg.lstsq(X,r.to_numpy(),rcond=None)[0]
    np.testing.assert_allclose(X.T@R,0.,atol=1.e-6)
    w=pd.DataFrame(R,index=r.index,columns=r.columns)
    test=[]
    for i in names+['observed']:
        for target in ['observed','value']:
            if target==i:continue
            test.append(dict(model=i,target=target,standard=rho(d[i],d[target]),
                      after_strip=rho(w[i],w[target]),corr_spill=rho(d[i],d.ALspill),
                      corr_width=rho(d[i],d.ALwidth)))
    a=save('attribution_control',test)
    out=d[['row','fov','af','observed','value']].copy()
    y=d.value.values
    base=[[],['baseD'],['baseD','change','capshift'],['ALwidth']]
    report=[]
    for items in base:
        p0=predict(d,items) if items else np.zeros(len(y))
        for col in names:
            if col in items or ('change' in items and col=='capD'):continue
            if items and not any(col.endswith(v) for v in ['ALspill','ALtailcore','ALwidth']):continue
            u=items+[col]
            if np.linalg.matrix_rank(d[u].values)<len(u):continue
            p1=predict(d,u)
            out['+'.join(u)]=p1
            rows=[]
            for j in range(1,8):
                t=d.row.values==j
                rows.append(float(rms((y-p0)[t])-rms((y-p1)[t])))
            report.append(dict(baseline='+'.join(items) or 'zero',added=col,old=rms(y-p0),new=rms(y-p1),
                change=rms(y-p0)-rms(y-p1),rho=rho(p1,y),helped_rows=int(sum(np.array(rows)>0)),
                **dict(zip(['row%d'%j for j in range(1,8)],rows))))
    res=save('attribution_prediction',report)
    save('attribution_cells',out.reset_index())
    print(a.query("target=='value'").round(3).to_string(index=False))
    print(res[res.added.isin(['ALwidth','ALspill','ALtailcore','baseD','change','peak_ALspill','count_ALspill'])].iloc[:,:7].round(2).to_string(index=False))
if __name__=='__main__':main()
