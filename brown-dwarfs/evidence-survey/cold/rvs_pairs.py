"""Pairwise velocity shifts with no knowledge of the systemic velocity.

Learn the nuisance broadening distribution by omitting both visits. Each
check integrates over an unknown velocity for each of the two observations,
conditional on this nuisance distribution. The grid is identical for both.
"""
from rvs_pixel import *
def calc(key,ref,mask,weight='main',sel='clean'):
    R,_,_,_=data(key,sel)
    core=mask=='line'
    label=f'core_{key}_{ref}_{weight}_{sel}_0_0.5' if core else f'{key}_{ref}_{mask}_{weight}_{sel}'
    with np.load(CACHE/f'{label}.npz')as f:
        v=f['v'];L=f['L'].reshape(-1,len(R),len(v))
        assert list(f['id'])==[int(r['tid'])for r in R]
    y0=L.sum(1)
    rows=[]
    for i,j in itertools.combinations(range(len(R)),2):
        dt=float(R[j]['BJD_TDB'])-float(R[i]['BJD_TDB'])
        if dt>=.8:continue
        shift=float(R[j]['v'])-float(R[i]['v'])
        U=y0-L[:,i]-L[:,j]
        U=logsumexp(U,axis=1);U-=logsumexp(U)
        # Integrate the two velocities without selecting a local likelihood
        # peak. Compute the true difference distribution on the discrete grid.
        d=np.arange(1-len(v),len(v))*(v[1]-v[0])
        q=np.add.outer(np.zeros(len(v),int),np.arange(len(v)))-np.arange(len(v))[:,None]
        Ld=np.full(len(d),-np.inf)
        for w,x,y in zip(U,L[:,i],L[:,j]):
            z0=x[:,None]+y[None,:]
            # The broad tails are kept even at differences excluded
            # by many log units, including the published point estimate.
            vmax=z0.max()
            temp=np.bincount((q+len(v)-1).ravel(),weights=np.exp(z0.ravel()-vmax),minlength=len(d))
            B=np.log(np.maximum(temp,1.e-300))+vmax+w
            # Restore exact tails to the tested differences if necessary.
            for h in set([len(v)-1]+[np.argmin(abs(d-k))for k in [np.floor(shift),np.ceil(shift),shift]]):
                if temp[h]<1.e-230:B[h]=logsumexp(np.diagonal(z0,offset=h+1-len(v)))+w
            Ld=np.logaddexp(Ld,B)
        a=np.exp(Ld-logsumexp(Ld))
        h=qnum(d,Ld)
        # Conditional likelihood at a forced shift, allowing the first
        # velocity to range uniformly over its allowed interval.
        cond=Ld-np.log(len(v)-np.abs(np.arange(1-len(v),len(v))))
        rows.append(dict(key=key,ref=ref,mask=mask,weight=weight,filt=sel,tid1=R[i]['tid'],tid2=R[j]['tid'],
            dt=dt,published=shift,puberr=np.hypot(float(R[i]['err']),float(R[j]['err'])),
            lnPub0=np.interp(shift,d,cond)-cond[len(v)-1],gt20=a[abs(d)>20.].sum(),gt50=a[abs(d)>50.].sum(),**h))
    return rows
if __name__=='__main__':
    cases=list(itertools.product(['w21','gl752'],['all','metal','split','line'],['main','diag','safe']))
    x=int(os.getenv('SLURM_ARRAY_TASK_ID','0'))
    out=[]
    for r,m,w in cases[x::6]:
        out.extend(calc('w34',r,m,w))
    save(F/'cores'/f'pair_{x}.csv',out)
    print(x,len(out))
