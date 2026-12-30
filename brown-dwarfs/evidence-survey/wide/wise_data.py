"""Build an external likelihood from same-frame B-A WISE pairs.

Capture from ../companion-data/results/wise_pairs.csv. No external dependency
needed after capture. Reproduce every released robust centroid and covariance,
including a matrix orbital-response weight for each original exposure.
"""
from wide import *
from scipy.linalg import block_diag,orth
from itertools import groupby
def capture():
    d=W.parent.parent/'companion-data'/'results'
    data=read(d/'wise_pairs.csv')
    use=[r for r in data if r['field'] in ('al','koe') and r['good']=='True']
    ids={(r['field'],r['scan_id'],r['frame_num']) for r in use}
    assert len(ids)==len(use) and all(abs(float(r['mjd_B'])-float(r['mjd_A']))<1.e-6 for r in use)
    assert all(r['parity_B']==r['parity_A'] for r in use)
    names='field scan_id frame_num era mjd_B source_id_B source_id_A days_A days_B parity_B pf_e_B pf_n_B east north var_e var_n cov'.split()
    save(W/'wise_frames.csv',[{k:r[k] for k in names} for r in use])
    out=[]
    for key in ['al','koe']:
        ref=[r for r in read(d/'wise_epochs.csv') if r['field']==key and r['cut']=='good' and r['centroid']=='robust']
        epochs=series(key)
        assert len(ref)==len(epochs)
        for r,(a,w,b) in zip(ref,epochs):
            assert int(r['n'])==len(w) and r['era']==a['era']
            diff=max(abs(float(r[k])-a[k]) for k in a if k!='era')
            assert diff<1.e-7
            out.append(dict(field=key,day=a['day'],n=len(b),max_error=diff,**{k:a[k] for k in ('east','north','var_e','cov','var_n','era','parity')}))
        print(key,len(ref),sum(len(g) for _,_,g in epochs),max(a['max_error'] for a in out))
    save(W/'wise_check.csv',out)
def mat(g,keys):
    return np.column_stack([col(g,k) for k in keys.split()])
def series(key):
    rows=sorted((r for r in read(W/'wise_frames.csv') if r['field']==key),key=lambda r:float(r['mjd_B']))
    group=np.cumsum(np.r_[1,[(float(a['mjd_B'])-float(b['mjd_B'])>20. or
          a['parity_B']!=b['parity_B'] or a['era']!=b['era']) for a,b in zip(rows[1:],rows)]])
    out=[]
    for _,seq in groupby(zip(group,rows),lambda a:a[0]):
        g=[a[1] for a in seq]
        if len(g)<3:continue
        v=mat(g,'east north');V=mat(g,'var_e cov cov var_n').reshape(-1,2,2)
        iv=np.linalg.inv(V)
        z=np.median(v,axis=0)
        for _ in range(8):
            r=v-z;chi=np.einsum('ij,ijk,ik->i',r,iv,r)
            w=np.minimum(1.,2.8/np.sqrt(chi.clip(1.e-10)))
            h=w[:,None,None]*iv
            C=np.linalg.inv(h.sum(axis=0))
            z=C@np.einsum('ijk,ik->j',h,v)
        response=C@h
        assert np.max(abs(response.sum(axis=0)-np.eye(2)))<1e-11
        C*=max(1.,chi@w/max(1,2*len(v)-2))
        weights=w*np.trace(iv,axis1=1,axis2=2);weights/=weights.sum()
        dt=col(g,'days_B')
        pm=np.einsum('ijk,i->jk',response,dt)/YEAR
        pf=np.einsum('ijk,ik->j',response,mat(g,'pf_e_B pf_n_B'))
        a=dict(day=weights@dt,parity=int(float(g[0]['parity_B'])),era=g[0]['era'],pf_e=pf[0],pf_n=pf[1],
            pm_ee=pm[0,0],pm_en=pm[0,1],pm_ne=pm[1,0],pm_nn=pm[1,1],
            east=z[0],north=z[1],var_e=C[0,0],var_n=C[1,1],cov=C[0,1])
        out.append((a,response,g))
    return out
def prepared(n):
    pieces=series({'k1':'koe','al189':'al'}[n])
    rows=[r for r,_,_ in pieces];frames=sum([b for _,_,b in pieces],[])
    dt=mat(frames,'days_A days_B')
    base=block_diag(*[a.transpose(1,0,2).reshape(2,-1) for r,a,b in pieces])
    ref=mat(rows,'east north').ravel()
    assert np.max(abs(base@mat(frames,'east north').ravel()-ref))<1.e-7
    factors={}
    for floor,parity,free in ((15,True,True),(30,True,True),(0,True,True),(15,False,True),(15,True,False)):
        x=[np.ones(len(rows))]
        if parity:x.append(col(rows,'parity'))
        for era in sorted({r['era'] for r in rows}-{'neo'}):x.append(np.array([r['era']==era for r in rows],float))
        X=np.column_stack([np.kron(np.column_stack(x),np.eye(2)),mat(rows,'pm_ee pm_en pm_ne pm_nn').reshape(-1,2)])
        if free:X=np.column_stack([X,mat(rows,'pf_e pf_n').ravel()])
        V=mat(rows,'var_e cov cov var_n').reshape(-1,2,2)+floor**2*np.eye(2)
        L=block_diag(*np.linalg.inv(np.linalg.cholesky(V)))
        q=orth(L@X);p=L-q@(q.T@L)
        assert np.max(abs(p@X))<1.e-9
        factors[(floor,parity,free)]=(p,p@ref,len(p)-q.shape[1])
    return dt,base,factors
if __name__=='__main__':capture()
