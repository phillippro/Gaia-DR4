"""Do the synthetic bias models predict where along the row astrometry is distorted?

The mask experiment is a response per percentage point, not a fitted model.
Use astrometric residuals from different stars, discard each transit's common
mode, and test the relative curvature after removing affine magnitude trends.
"""
from scans import *
from focal import joined,vectorized_null
from masked import GRID, RESPONSE
from external import matrix,huber
from scipy.stats import spearmanr

def solve(q,version):
    if version=='strict':
        q=q[(~q.peak)&(~q.blend)&(q.ci>=100)&(q.ci<1900)&~((q.af==9)&(q.row==3))]
    if version=='grid':
        q=q[q.g_ipd.between(GRID[0],GRID[-1])]
    x=q[q.groupby('idx').af.transform('size')>=5].copy()
    x['r']=x.al-x.groupby('idx').al.transform('mean')
    assert x.groupby('idx').r.mean().abs().max()<1.e-5
    m=x.groupby(['cell','sid'])[['r','g_ipd','nu']].median().reset_index()
    out=[]
    for cell,a in m.groupby('cell'):
        X=matrix(a.g_ipd.values,a.nu.values)
        assert np.linalg.matrix_rank(X)==5
        b=huber(X,a.r.values)
        out.append(dict(cell=cell,count=len(a),observed=b[-1]))
    return pd.DataFrame(out).set_index('cell'),len(x),x.sid.nunique()

def run():
    a=load('mask_cells')
    X=np.c_[np.ones(len(GRID)),GRID-4.,(GRID-4.)**2]
    model={}
    for name in RESPONSE:
        table=a.pivot(index='cell',columns='G',values=name)
        assert np.allclose(table.columns.values,GRID) and np.isfinite(table.values).all()
        model[name]=pd.Series(np.linalg.lstsq(X,table.values.T,rcond=None)[0][-1],index=table.index)
    design=pd.DataFrame(model)
    np.testing.assert_allclose(design.ALwidth,design.ALtrail,atol=1.e-6)
    t,v,d=read()
    q=joined(t,v,d)
    q=q[(q.role=='field')&(q.img.fillna('')=='')&(q.G<5)&(q.af>1)&q.sat&(q.gate==4)]
    assert set(q.sid).isdisjoint(t[t.img.fillna('')!=''].sid)
    details=[];records=[]
    for variant in ['main','strict','grid']:
        obs,n,stars=solve(q,variant)
        r=obs.join(design).dropna().reset_index()
        r['fov']=r.cell//100
        r['row']=r.cell//10%10
        r['af']=r.cell%10
        mix=RESPONSE+['observed']
        r[mix]-=r.groupby(['fov','row'])[mix].transform('mean')
        details.append(r.assign(variant=variant))
        for field,b in [('both',r),('first',r[r.fov==1]),('second',r[r.fov==2])]:
            y=b.observed.values
            for name in RESPONSE:
                x=b[name].values
                rho,pr=vectorized_null(x,y,(b.fov*10+b.row).values,9801)
                np.testing.assert_allclose(spearmanr(x,y)[0],rho,atol=1.e-8)
                records.append(dict(variant=variant,field=field,model=name,windows=n,stars=stars,cells=len(b),
                    min_stars=int(b['count'].min()),rho=rho,permutation=pr,agree=int(sum(x*y>0)),
                    rms0=np.sqrt(np.mean(y*y)),rms1=np.sqrt(np.mean((x-y)**2)),rms_model=np.sqrt(np.mean(x*x))))
    save('mask_cell_fits',pd.concat(details,ignore_index=True))
    s=save('mask_matches',records)
    print(s.query("variant=='main'").round(3).to_string(index=False))
if __name__=='__main__':run()
