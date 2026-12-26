"""Prospective comparison. Every evaluation source has a fixed external correction."""
from study import *

def effects(s,m,b):
    """Each column is the RMS of the additional orbital component, after 5p removal."""
    Z=np.column_stack([s.y[:,m],np.ones(len(s.g)),s.Z])
    U=residual(s.X,Z)
    T=wave(s.a,P)
    M=np.eye(len(s.X))-project(s.X)@project(s.X).T
    R=project(M@T).transpose(0,2,1)@U
    W=np.column_stack([np.ones(len(b)),-b[:,:4]@s.H,-b[:,4:]])
    return np.linalg.norm((W@R.reshape(-1,R.shape[-1]).T).reshape(-1,len(P),4),axis=-1)/np.sqrt(len(s.X))

def score_star(s,m,name):
    b=coefs(m,name)
    e=s.held()
    d=np.zeros((len(b),e.shape[1]))
    d[:,m]=1.
    d[:,2]=-b[:,:4]@s.H
    d[:,3:]=-b[:,4:]
    cv=np.sqrt(np.maximum(0.,np.einsum('ij,ij->i',d@(e.T@e/len(e)),d)))
    resid=errors(e,s,b[0],m)
    close(cv[0],rms(resid))
    projection=effects(s,m,b)
    y=s.y[:,m]-s.corr(b[0])
    Q=project(s.X)
    err=y-Q@(Q.T@y)
    for j,A in enumerate(wave(s.a,P)):
        D=np.c_[s.X,A]
        direct=y-D@np.linalg.lstsq(D,y,rcond=None)[0]
        close(projection[0,j],rms(err-direct))
    return cv,projection,resid,err

def groups(a):
    yield 'all',np.arange(len(a))
    for col in ['side','tier']:
        for k in sorted(a[col].unique()):
            yield k,np.where(a[col]==k)[0]
    for col in ['strict','historical_RV']:
        yield col,np.flatnonzero(a[col].to_numpy())

def summaries(x,indices):
    v=x[0]
    draw=np.median(np.take_along_axis(x[1:],indices,axis=1),axis=1)
    lo,hi=interval(draw)
    return dict(n=len(v),median=np.median(v),lo=lo,hi=hi,**sign_test(v))

def study():
    lock()
    all_sources=roster()
    a=all_sources[all_sources.status=='included'].reset_index(drop=True)
    s=cohort()
    assert list(a.source_id)==[j.sid for j in s]
    store_table('roster',all_sources)
    summary=[]
    details=[]
    visit=[]
    ref=table('new_cohort_stars',OBS)
    for item in s:
        f=item.a.copy()
        f['G']=item.st.G
        f['color']=item.st.color
        visit.append(f)
    for mi,m in enumerate(METHODS):
        scores={}
        contrast={}
        for name in NAMES:
            pred=[]
            annual=[]
            for i,item in enumerate(s):
                cv,z,held,r5=score_star(item,mi,name)
                if name=='raw':
                    item.uncorrected=z
                D=item.uncorrected-z
                C=D[:,1]-.5*(D[:,0]+D[:,2])
                pred.append(cv)
                annual.append(C)
                k=coefs(mi,name)[0]
                v=item.corr(k)
                if name in ['old','G_only']:
                    alias='affine' if name=='old' else name
                    check=ref[(ref.source_id==item.sid)&(ref.method==m)&(ref.model==alias)].iloc[0]
                    close([v.mean(),*D[0],C[0]],check[['prediction','D160','D385','D642','contrast']].to_numpy(float),1.e-6)
                if name=='visits':
                    close(v,row_model(item,mi))
                    visit[i][m+'_bias_uas']=v
                    visit[i][m+'_corrected_uas']=item.y[:,mi]-v
                    visit[i][m+'_residual_uas']=r5
                    visit[i][m+'_held_uas']=held
                details.append(dict(source_id=item.sid,hip_id=item.hip,side=item.st.split,tier=a.tier[i],
                    method=m,model=name,visits=item.st.n,groups=item.st.groups,mean_bias=v.mean(),rms_five=rms(r5),
                    cv=cv[0],gain_over_raw=(scores['raw'][0,i]-cv[0] if name!='raw' else 0.),
                    rms160=z[0,0],rms385=z[0,1],rms642=z[0,2],D160=D[0,0],D385=D[0,1],D642=D[0,2],
                    contrast=C[0]))
            scores[name]=np.stack(pred,axis=1)
            contrast[name]=np.stack(annual,axis=1)
        comparisons=[('old','visits'),('G_only','visits_G'),('raw','visits'),('G_only','visits'),
                     ('raw','old'),('raw','G_only'),('raw','visits_G'),('visits_G','visits'),('old','visits_G')]
        for group,j in groups(a):
            if len(j)==0:continue
            idx=np.random.default_rng(TEST_SEED).integers(len(j),size=(BOOT,len(j)))
            for old,new in comparisons:
                A=scores[old][:,j]
                B=scores[new][:,j]
                summary.append(dict(method=m,sample=group,endpoint='gain',reference=old,model=new,
                    before=np.median(A[0]),after=np.median(B[0]),**summaries(A-B,idx)))
            for name in NAMES[1:]:
                summary.append(dict(method=m,sample=group,endpoint='contrast',reference='raw',model=name,
                    **summaries(contrast[name][:,j],idx)))
    f=pd.DataFrame(summary)
    store_table('transfer',f)
    long=pd.DataFrame(details)
    store_table('per_star',long)
    store_table('visits',pd.concat(visit,ignore_index=True))
    x=long[long.method=='median'].pivot(index='source_id',columns='model',values='cv')
    x.columns=['cv_'+k for k in x.columns]
    x['gain']=x.cv_old-x.cv_visits
    r=a[['source_id','hip_id','HD','SpType','side','tier','evidence','phot_g_mean_mag','bp_rp',
          'parallax','ruwe','visits','groups','gate4','saturated']].merge(x.reset_index(),on='source_id',validate='one_to_one')
    store_table('stars',r)
    print(f[(f.method=='median')&(f.endpoint=='gain')&(f.reference=='old')&(f.model=='visits')].round(3).to_string(index=False),flush=True)
    print(f[(f.method=='median')&(f['sample']=='all')&(f.endpoint=='contrast')].round(3).to_string(index=False),flush=True)

if __name__=='__main__':study()
