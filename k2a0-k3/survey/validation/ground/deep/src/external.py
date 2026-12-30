"""RV-only validation conditional on nominated astrometric phases with no new period search."""
from joint import *
def orient(abc,P,e,plx):
    B,A,G,F=abc
    w=(np.arctan2(B-F,A+G)-np.arctan2(B+F,A-G))/2
    a,b=np.linalg.svd(np.reshape(abc,(2,2)),compute_uv=False)
    K=tau*149597870.7*a/(86400*P*plx)*np.sqrt(max(0,1-(b/a)**2)/(1-e*e))
    return np.array([np.cos(w),-np.sin(w)]),K
rng=np.random.default_rng(920661)
def groups(t,id):
    # group by instrument and contiguous clusters separated by less than two days
    ix=np.lexsort((t,id))
    code=np.zeros(len(t),int)
    code[ix]=np.cumsum((np.diff(id[ix],prepend=id[ix][0])!=0)|(np.diff(t[ix],prepend=t[ix][0])>2))
    return code
def rss(B,y):
    b=np.linalg.lstsq(B,y,rcond=1.e-10)[0]
    return y-B@b,b
def stats(y,s,D,U,g):
    X=D/s[:,None];z=y/s;W=U/s[:,None];Z=np.c_[X,W]
    r,b=rss(X,z);u,d=rss(Z,z)
    gain=r@r-u@u
    uniq=np.unique(g)
    signs=rng.choice([-1.,1.],(len(uniq),6000))
    Q=np.linalg.qr(rss(X,W)[0])[0]
    test=(Q.T@(r[:,None]*signs[g]))**2
    score=[];delete=[]
    for h in uniq:
        i=g!=h
        rb,a=rss(X[i],z[i]);rd,c=rss(Z[i],z[i])
        score.append([np.mean(((z[~i]-B[~i]@p)*s[~i])**2) for B,p in [(X,a),(Z,c)]])
        delete.append(rb@rb-rd@rd-W.shape[1]*np.log(i.sum()))
    rms0,rms1=np.sqrt(np.mean(score,axis=0))
    return dict(n=len(y),groups=len(uniq),chi2_null=r@r,chi2_alt=u@u,dBIC=gain-W.shape[1]*np.log(len(y)),p_sign=(np.sum(test.sum(0)>=gain-1e-9)+1)/6001.,rms0=rms0,rms1=rms1,groups_better=int(np.sum(np.diff(score,axis=1)<0)),worst_delete=min(delete),best_delete=max(delete),K=np.linalg.norm(d[-W.shape[1]:]))
def run():
    rows=[];out=[]
    for k in ['gj','hd','nu','tau']:
        h=I[k];m=h['model']
        q=R[R.source_id==h['sid']].copy()
        q['t']=q.obs_time_rv-2739.375;q['group']='Gaia'
        g=G[G.source_id==h['sid']].copy()
        v=pd.DataFrame(dict(t=q.t,y=q.radial_velocity,s=np.hypot(q.radial_velocity_error,.2),label=q.group))
        if len(g):v=pd.concat([v,pd.DataFrame(dict(t=g.JD-2457936.875,y=g.rv_kms,s=np.hypot(g.error_kms,.2 if k=='gj' else .05),label=g.instrument))],ignore_index=True)
        for sample in (['Gaia','ground','all','remove_largest'] if len(g) else ['Gaia','remove_largest']):
            z=(v[v.label!='Gaia'] if sample=='ground' else v[v.label=='Gaia'] if sample=='Gaia' else v).copy().sort_values('t')
            t=z.t.to_numpy();y=z.y.to_numpy();s=z.s.to_numpy()
            label=z.label.to_numpy();offsets=pd.get_dummies(label).to_numpy(dtype=float)
            codes=groups(t,offsets.argmax(axis=1)); gaia=(label=='Gaia')
            el=m['elements'][2]
            direction,K=orient(m['coeff'][-1],el[0],el[1],m['plx_fit'])
            for base in ['cat','astrometry']:
                par=h['cat'] if base=='cat' else m['elements'][:2]
                D=np.c_[offsets,xy(t,par,True)]
                ss=s.copy()
                if gaia.sum():
                    a=gaia;U=np.c_[np.ones(a.sum()),D[a,-4:]]
                    r,_=rss(U/s[a,None],y[a]/s[a])
                    scale=max(1,np.sqrt(np.mean(r*r)))
                    ss[a]*=scale
                else:scale=1.
                keep=np.ones(len(y),bool);drop_t=np.nan
                if sample=='remove_largest':
                    r,_=rss(D/ss[:,None],y/ss);i=np.argmax(abs(r))
                    keep=codes!=codes[i];drop_t=t[i]
                gnew=np.unique(codes[keep],return_inverse=True)[1]
                B=xy(t,[el],True);phi=B@direction
                for name,design in [('sky',phi[:,None]),('ecc',B),('circular',xy(t,[[el[0],0,0]],True))]:
                    a=stats(y[keep],ss[keep],D[keep],design[keep],gnew)
                    rows.append(dict(target=k,sample=sample,base=base,signal=name,drop_t=drop_t,Gaia_scale=scale,K_dark=K,**a))
                if base=='cat' and sample in ('all','Gaia'):
                    b=D/ss[:,None];Y=y/ss
                    null=rss(b,Y)[0]
                    mrv=rss(b,phi/ss)[0]
                    amp=null@mrv/(mrv@mrv)
                    for i in range(len(y)):
                        out.append(dict(target=k,sample=sample,t=t[i],label=label[i],obs=y[i],err=ss[i],residual=null[i]*ss[i],fitted_projection=amp*mrv[i]*ss[i],dark_projection=K*mrv[i]*ss[i]))
    pd.DataFrame(rows).to_csv('results/rv_checks.csv',index=False)
    pd.DataFrame(out).to_csv('results/rv_residuals.csv',index=False)
if __name__=='__main__':run()
