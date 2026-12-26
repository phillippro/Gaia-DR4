"""Check the training rule by changing the order of operations and the solver."""
from offset_training import *
from scipy.optimize import minimize_scalar
from positive import held

def check_subsets():
    lock()
    base=eg.read('offset_draws')
    p=st.original()
    sets=np.random.default_rng(st.TRAIN_SEED).choice(p.train,(st.BOOT,len(p.train)))
    trials=np.r_[0,np.sort(np.random.default_rng(2026122610).choice(np.arange(1,10001),32,replace=False))]
    # Fit each star's normal equations directly to the responses and combine the
    # squared errors at trial values of lambda. Do not reuse moments() or choose().
    result=[]
    for m,key in enumerate(st.METHODS):
        ref=base[base.method==key].set_index('draw')
        first=eg.read('offset_point')
        eg.check(ref.loc[0].fraction,first[(first.method==key)&(first.loss_stars=='all')].fraction.iloc[0])
        fits=[]
        for v in trials:
            tr=sets[v-1] if v else p.train
            for i in np.unique(tr):
                fits.append((int(v),int(i),int((tr==i).sum()),tr[tr!=i]))
        curves={k:[] for k in trials}
        for count in sorted(set(z[2] for z in fits)):
            rows=[z for z in fits if z[2]==count]
            for start in range(0,len(rows),512):
                df=rows[start:start+512]
                tr=np.stack([z[3] for z in df])
                assert (tr!=np.array([z[1] for z in df])[:,None]).all()
                par=st.fit(p,m,'visits',tr)
                for (v,i,n,_),b in zip(df,par):
                    s=p.stars[i]
                    y=s.y[:,m]-s.corr(b)
                    fixed=held(s,m,y,s.X)
                    free=held(s,m,y,np.c_[s.X,np.ones(len(y))])
                    den=fixed@fixed+free@free
                    scale=np.sqrt(n/(58.*den))
                    curves[v].append(np.stack([fixed,free],axis=1)*scale)
        for v in trials:
            pair=np.vstack(curves[v])
            def risk(x):
                a=pair[:,0]*(1.-x)+pair[:,1]*x
                return a@a
            opt=minimize_scalar(risk,method='bounded',bounds=(0.,1.),options={'xatol':1.e-11})
            t=min((0.,1.,opt.x),key=risk)
            a=ref.loc[v]
            eg.check([risk(0),risk(1),risk(t)],[a.loss_fixed,a.loss_free,a.loss_mixed],1.e-9)
            eg.check(t,a.fraction,1.e-6)
            result.append(dict(method=key,draw=v,n_unique=len(curves[v]),direct=t,fast=a.fraction,
                   fraction_difference=abs(t-a.fraction),loss_difference=abs(risk(t)-a.loss_mixed)))
        print('Direct nested recalculation',key,len(trials),'sets',flush=True)
    eg.save('offset_audit',result)
    print(pd.DataFrame(result).groupby('method')[['fraction_difference','loss_difference']].max())
if __name__=='__main__':check_subsets()
