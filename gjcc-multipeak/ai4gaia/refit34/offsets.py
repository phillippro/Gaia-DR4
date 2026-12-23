"""Sensitivity only. Tie instrument zero points to Gaia by stated Gaussian widths.
This experiment also uses singleton RVs. It does not replace the free-offset fit.
"""
from joint import *
def anchored(sub,dr,inflate=1.):
    pri={'GaiaRVS':0.,'APOGEE':.5,'RAVE':1.,'BOSS':3.,'LAMOST_MRS':1.5,'LAMOST_LRS':4.}
    t=(sub.tcb_jd.to_numpy()-2457936.875)/365.25
    v=sub.rv_kms.to_numpy();v=v-v.mean()
    h=rvshape(dr,t)
    cov=np.diag(sub.err_kms.to_numpy()**2+np.array([FLOORS[x] for x in sub.instrument])**2)
    for inst,g in sub.groupby('instrument'):
        sel=(sub.instrument==inst).to_numpy().astype(float)
        cov+=np.outer(sel,sel)*(pri[inst]*inflate)**2
    null=[];ell=[]
    for j in .03*np.exp(np.log(200/.03)*(np.arange(44)+.5)/44):
        V=cov+j*j*np.eye(len(sub))
        W=np.linalg.inv(V)
        X=W.sum(axis=1)
        R=W-np.outer(X,X)/X.sum()
        g=np.sum((h@R)*h,axis=1)
        b=h@(R@v)
        null.append(-.5*(np.linalg.slogdet(V)[1]+np.log(X.sum())+v@R@v))
        ell.append(.5*(b*b/(g+.01)-np.log1p(100*g)))
    return logsumexp(np.array(ell)+np.array(null)[:,None],axis=0)-logsumexp(null)
if __name__=='__main__':
    rv=pd.read_csv('rv_epochs.csv',dtype={'source_id':str})
    rows=[]
    for sid,g in rv.groupby('source_id'):
        if len(g.instrument.unique())<2:continue
        draw=np.vstack([np.load('cache/'+sid+'_'+str(i)+'.npz')['draw'] for i in [0,1]])
        for fac in (1.,2.):
            lr=anchored(g,draw,fac)
            w=wnorm(lr)
            p=q(draw[:,0],w)
            rows.append(dict(idx=list(DATA).index(sid)+1,source_id=sid,width_factor=fac,lnB_rv=le(lr),ess=1./(w@w),P16=p[0],P50=p[1],P84=p[2]))
    d=pd.DataFrame(rows).sort_values('idx');d.to_csv('offsets.csv',index=False,float_format='%.8g');print(d.round(2).to_string(index=False))
