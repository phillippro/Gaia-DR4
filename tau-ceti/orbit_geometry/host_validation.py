"""Out-of-star RV-stability tests and transfer to known companion controls."""
from offset_training import *
import positive as po
import known_rv as kr
import packets
def star_specific(p,m,omit):
    idx=p.train if omit is None else p.train[p.train!=omit]
    leave=np.stack([idx[idx!=i] for i in idx])
    assert (leave!=idx[:,None]).all()
    if omit is not None:assert not np.any(leave==omit)
    b=st.fit(p,m,'visits',idx)
    bp=st.fit(p,m,'visits',leave)
    moments_all=[]
    for k,i in enumerate(idx):
        s=p.stars[i]
        E,_=preserve(s)
        moments_all.append(moments(s,E,m,bp[k:k+1])[0])
    w=float(choose(normalize(np.array(moments_all)).mean(0)))
    if omit is None:
        eg.check(b,st.coefs(m,'visits')[0])
        eg.check(w,eg.read('preserve_point').query("loss_stars=='all'").fraction.values[m])
    return b,w

def fixed_offsets(s,m,y,A,w):
    X=s.X
    Q=eg.wave(s.a,eg.DAYS)[0]
    fit=np.c_[X,Q,np.ones(len(X))]
    r0=po.held(s,m,y,X)
    r1=po.held(s,m,y,np.c_[X,A])
    out0=r0.copy();out1=r1.copy()
    for j,g in enumerate(np.unique(s.g)):
        k=s.g!=g
        v=y+s.fold[j,:,m]-s.y[:,m]
        c=np.linalg.lstsq(fit[k],v[k],rcond=None)[0][-1]*w
        for U,out in [(X,out0),(np.c_[X,A],out1)]:
            b,_,rank,_=np.linalg.lstsq(U[k],v[k]-c,rcond=None)
            assert rank==U.shape[1]
            out[~k]=v[~k]-c-U[~k]@b
    return dict(fraction=w,fixed_no=eg.rms(r0),fixed_with=eg.rms(r1),
           fixed_gain=eg.rms(r0)-eg.rms(r1),preserve_no=eg.rms(out0),preserve_with=eg.rms(out1),
           preserve_gain=eg.rms(out0)-eg.rms(out1),n=len(y),groups=len(np.unique(s.g)))

def run():
    lock()
    assert st.digest(eg.R/'Host_check.md')==(eg.R/'Host_check.sha256').read_text().split()[0]
    p=st.original()
    ref=st.table('comparison_stars')
    point=eg.read('preserve_point').query("loss_stars=='all'").set_index('method').fraction
    stable=[];controls=[]
    for m,key in enumerate(st.METHODS):
        screen=ref[(ref.method==key)&(ref.tier=='screened_RV')]
        assert len(screen)==8 and (screen.batch=='train').sum()==7
        for x in screen.itertuples():
            j,=np.flatnonzero(p.s.source_id.values==x.source_id)
            s=p.stars[j]
            b,w=star_specific(p,m,j if j in p.train else None)
            t=fixed_offsets(s,m,s.y[:,m]-s.corr(b),eg.wave(s.a,eg.DAYS)[0],w)
            eg.check(t['fixed_no'],x.cv_visits)
            stable.append(dict(method=key,source_id=x.source_id,hip_id=s.hip,batch=x.batch,ntrain=57 if j in p.train else 58,**t))
        q=st.beta_star()
        b,c=po.PIC['b'],po.PIC['c']
        y=q.y[:,m]-q.corr(st.coefs(m,'visits')[0])-po.angular(b,q.st.parallax,c['m'])*po.reflex(q,b)
        res=fixed_offsets(q,m,y,po.reflex(q,c),point.loc[key])
        v=st.table('pic_test').query("model=='visits' and outer=='predicted_b' and method==@key").iloc[0]
        eg.check([res['fixed_no'],res['fixed_with']],[v.rms_0,v.rms_fit])
        controls.append(dict(method=key,source_id=q.sid,hip_id=q.hip,source='reference',label='beta Pic c',
                      period_d=365.25*c['P'],ecc=c['e'],columns=1,**res))
        print('Completed',key,'and beta Pic c',flush=True)
    for batch in ('brightness','captest'):
        ids=st.table(batch+'_rv_periods').source_id.unique()
        if any(not (UP/batch/'cache'/(sid+'.csv')).exists() for sid in ids):packets.validate(expand=True)
        previous=st.table('rv_hosts').query("model=='capped' and source=='archive' and baseline=='five'")
        sel=previous[previous.source_id.isin(ids)]
        cache={}
        for row in sel.itertuples():
            if row.source_id not in cache:cache[row.source_id]=kr.single(batch,row.hip_id)
            s=cache[row.source_id]
            assert s.sid==row.source_id
            m=list(st.METHODS).index(row.method)
            b=kr.params(s,m,'capped')[0]
            A=kr.basis(s,row.period_d,row.e,row.tperi,row.K_mps)
            res=fixed_offsets(s,m,s.y[:,m]-s.corr(b),A,point.loc[row.method])
            eg.check([res['fixed_no'],res['fixed_with']],[row.cv0,row.cv1],1.e-5)
            controls.append(dict(method=row.method,source_id=s.sid,hip_id=s.hip,source='capped',label=row.label,
                         period_d=row.period_d,ecc=row.e,columns=4,**res))
    assert len(stable)==16 and len(controls)==26
    eg.save('stable_stars',stable)
    eg.save('known_hosts',controls)
    t=pd.DataFrame(stable)
    a=pd.DataFrame(controls)
    for m,key in enumerate(st.METHODS):
        q=t[t.method==key]
        print(key,'stable sample',len(q),'positive orbit change fixed / preserve',sum(q.fixed_gain>0),sum(q.preserve_gain>0),
              'median gain fixed / preserve',q.fixed_gain.median(),q.preserve_gain.median())
    print(a[a.label.isin(['beta Pic c','ups And d','ups Leo b'])][['method','label','fixed_gain','preserve_gain']].round(3).to_string(index=False))
if __name__=='__main__':run()
