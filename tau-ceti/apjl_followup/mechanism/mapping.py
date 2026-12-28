"""Two coordinate descriptions of the same accepted samples, not two independent fits."""
from scans import *
from pixels import loadpix, fourier
from focal import joined
from levels import regression,central
from external import matrix,huber
from curves import fit
def linked(t,v,d,partial=False):
    p=loadpix(partial)
    q=joined(t,v,d)
    a=p.join(q.drop(columns=['sid','idx','af']),on='ccd_index')
    assert (a.gate==4).all()
    for col in ['sid','idx','af']:
        assert np.array_equal(a[col].values,q.loc[p.ccd_index,col].values)
    a['region']=np.select([a.role=='case',a.G<2.81,a.G<3.81,a.G<5,a.G<6],['case','very','range','edge_mid','onset'],'dim')
    return a

def partitions(t,v,a):
    a=a[(a.role!='control')&(a.G<5)&a.sat&(~a.disagree)].copy()
    # A broad cutoff around the only plausible phase branch, then a tighter check.
    diff=((a.d_phase-.38+.50)%1)-.50
    a['wrap']=diff
    a['grid_frac']=diff*a.size_al*1000.
    a['shifted']=(diff-.01)*a.size_al*1000.
    results=[]
    for key,mask,term in [
               ('standard',abs(diff)<.10,'grid_frac'),('alternate',abs(diff)<.10,'shifted'),
               ('strict',(abs(diff)<.05)&(a.af>1)&(a.gateflags==0)&(~a.peak)&(~a.blend)&
                         (~((a.row==3)&(a.af==9)))&(a.ci>=100)&(a.ci<1900),'grid_frac')]:
        q=a[mask].copy();q['frac']=q[term];q['aligned']=q.al-q.frac
        print('Coordinate sample',key,len(q),'of',len(a),flush=True)
        q=q[q.groupby('idx').af.transform('size')>=5]
        subsets=['mean','median'] if key!='alternate' else ['mean']
        for method in subsets:
            y=q.groupby('idx')[['al','frac','aligned']].agg(method)
            h=v.join(y,how='inner')
            for sid,u in h.groupby('sid'):
                x=u[SKY].values
                f=u.fov.values
                if len(u)<20 or u.group.nunique()<10 or np.linalg.matrix_rank(np.c_[x,np.ones(len(f)),f])<7:continue
                info=dict(recipe=key,method=method,sid=sid,source_id=t.source_id[sid],visits=len(u),
                       G=t.G[sid],g_model=t.g_model[sid],nu=t.nu[sid],role=t.role[sid])
                r={}
                for feature in ['al','frac','aligned']:
                    fitted=regression(x,u[feature].values,f)
                    r[feature]=np.array([fitted[n] for n in ['common','delta','first','second']])
                if method=='mean':
                    np.testing.assert_allclose(r['al'],r['aligned']+r['frac'],atol=1.e-5)
                for j,k in enumerate(['common','delta','first','second']):
                    results.append(dict(**info,quantity=k,**{feature:y[j] for feature,y in r.items()}))
    return pd.DataFrame(results)

def slopes(z,main):
    out=[]
    for (key,method,quantity),u in z[z.role=='field'].groupby(['recipe','method','quantity']):
        X=matrix(u.g_model,u.nu)
        Y=u[['al','frac','aligned']].values
        y=Y[:,0]
        b=huber(X,y)
        w=np.sqrt(np.minimum(1.,150./np.maximum(abs(y-X@b),1.e-8)))
        # Exact, conditional additive decomposition on means, with a common weight per star.
        co=np.linalg.lstsq(w[:,None]*X,w[:,None]*Y,rcond=None)[0]
        assert abs(co[-1,0]-b[-1])<2.e-4
        if method=='mean':assert abs(co[-1,0]-co[-1,1]-co[-1,2])<1.e-5
        v=fit(u,['al','frac','aligned'],B=650 if main and key=='standard' else 180) if main else []
        for j,name in enumerate(['al','frac','aligned']):
            item=dict(recipe=key,method=method,quantity=quantity,component=name,n=len(u),intercept=co[0,j],
                      linear=co[-2,j],quadratic=co[-1,j],own_weight=huber(X,Y[:,j])[-1])
            if main:
                assert abs(v[j]['coefficient']-item['own_weight'])<.1
                item.update(lo=v[j]['lo'],hi=v[j]['hi'])
            out.append(item)
    return pd.DataFrame(out)
def run(partial):
    t,v,d=read()
    a=linked(t,v,d,partial)
    cut=a[(a.G<5)&(a.role=='field')&a.sat&~a.disagree]
    print('Matched, missing, outside 0.1',len(cut),cut.d_phase.isna().sum(),(abs(((cut.d_phase-.38+.50)%1)-.5)>=.1).sum())
    z=partitions(t,v,a)
    s=slopes(z,not partial)
    print(s.query('recipe=="standard"')[['method','quantity','component','n','linear','quadratic','own_weight']].round(1).to_string(index=False))
    print(z[(z.sid==0)&(z.recipe=='standard')][['method','quantity','al','frac','aligned']].round(1).to_string(index=False))
    if not partial:
        save('coordinate_stars',z);save('coordinate_fits',s)
if __name__=='__main__':run('--partial' in sys.argv)
