from common import *
with np.load('inputs/bases.npz') as f:
    bases=dict(f)
def spectra(name):
    sid,_,z,_=SNe[name]
    with np.load(f'inputs/{sid}_response.npz') as fp:
        return [tuple([k,phot.loc[k,'t'],M[b],y[b],e[b],np.flatnonzero(b)]) for k,M,y,e,b in
                zip(*(fp['rp_'+col] for col in ('tid','matrix','flux','error','mask')))]
def fit(spec,z,model='base',width=4.,shift=0,pedestal=True,profile=False):
    tid,t,M,y,e,index=spec
    keys=[k for k in bases if k.startswith(model)]
    nodes=np.array([int(k[len(model):]) for k in keys])
    c=656.46*(1+z)
    line=bases[f'{z}_{width}_{shift}']
    X=M@np.stack([bases[k] for k in keys]+[line]).T
    W=np.array([np.interp(c,nodes,b) for b in np.eye(len(nodes))])
    # Drop nodes with negligible leverage in RP
    use=(nodes>=600)&(nodes<1100)
    W=W[use]
    D=X[:,:-1][:,use]
    if pedestal: D=np.column_stack((D,np.ones(len(y))))
    D=np.column_stack((D,X[:,-1]))
    A=D/e[:,None]
    P=np.linalg.pinv(A)
    p=P@(y/e)
    C=P@P.T
    dof=len(y)-len(p)
    red=np.sum(((y-D@p)/e)**2)/dof
    j=np.zeros((2,len(p)))
    j[0,-1]=1.
    j[1,:len(W)]=W
    L,B=j@p
    if profile:
        # Align the native, unmasked sample numbers on the response peak.
        # Under the full fit, a pure line at the peak has height Q.
        peak=D[:,-1].argmax()
        scale=D[peak,-1]*phot.loc[tid,'g_flux']/1000.
        return pd.DataFrame(dict(tid=tid,t=t,sample=index-index[peak],
                        excess=(y-D[:,:-1]@p[:-1])/scale,
                        model=D[:,-1]*L/scale))
    cov=j@C@j.T*max(1,red)
    el,eb=np.sqrt(cov.diagonal())
    return dict(tid=tid,t=t,line=L,continuum=B,el=el,eb=eb,clb=cov[0,1],
                ew=L/B/(1+z),red=red,sn=L/el)

windows=[(420,480),(550,630),(740,800)]
variants={'reference':(), 'tight':('tight',), 'wide':('wide',),
          'narrow':('base',2.),'broad':('base',8.),
          'blue':('base',4.,-3),'red':('base',4.,3),
          'zero_offset':('base',4.,0,False),
          'control_blue':('base',4.,-15),'control_red':('base',4.,15)}
def main():
    rows=[]; draws=[]; spec=[];profiles=[]
    rng=np.random.default_rng(54158)
    for n,(_,_,z,_) in SNe.items():
        data=spectra(n)
        for s in data:
            if any(a<=s[1]<=b for a,b in windows):
                profiles.append(fit(s,z,profile=True).assign(name=n))
        for lab,variant in variants.items():
            d=pd.DataFrame([fit(s,z,*variant) for s in data]).sort_values('t').reset_index(drop=True)
            d['name']=n
            d['model']=lab
            g=phot.loc[d.tid]
            d['g']=g.g_flux.values/1000
            d['eg']=g.g_flux_error.values/1000
            d['q']=d.line/d.g
            d['eq']=np.hypot(d.el/d.g,d.q*d.eg/d.g)
            spec.append(d)
            for a,b in windows:
                v=d[d.t.between(a,b)].copy()
                # Instrumental errors conditional on the model and these times.
                groups=(v.t.diff()>1.).cumsum()
                q=v.q.to_numpy()
                loo=np.array([np.median(q[groups!=x]) for x in np.unique(groups)])
                row=dict(name=n,model=lab,start=a,end=b,t=v.t.median(),N=len(v),visits=groups.nunique(),
                         line=v.line.median(),G=v.g.median(),q=v.q.median(),
                         min_drop=min(loo),max_drop=max(loo),red=v.red.median())
                if lab=='reference':
                    arr=q[:,None]+v['eq'].to_numpy()[:,None]*rng.normal(size=(len(v),40000))
                    Q=np.median(arr,axis=0)
                    row['low'],row['high']=np.percentile(Q,[16,84])
                    draws.append(Q)
                rows.append(row)
    pd.concat(profiles).to_csv('results/rp_profiles.csv',index=False)
    tab=pd.DataFrame(rows)
    tab.to_csv('results/rp_windows.csv',index=False)
    pd.concat(spec).to_csv('results/rp_spectra.csv',index=False)
    tests=[]
    for name in SNe:
        a,b,c=tab[(tab.model=='reference')&(tab.name==name)].to_dict('records')
        slope=(a['line']-c['line'])/(a['G']-c['G'])
        host=a['G']-a['line']/slope
        tests.append(dict(name=name,slope=slope,host=1000*host,
                     predicted_mid=slope*(b['G']-host),observed_mid=b['line']))
    pd.DataFrame(tests).to_csv('results/dilution.csv',index=False)
    H1,H2,H3,D1,D2,D3=draws
    print('D-H late and difference of changes',np.percentile([D3-H3,(D3-D1)-(H3-H1)],[16,50,84],axis=1))
    f=tab.pivot(index='model',columns=['name','start'],values='q')
    f['late_diff']=f[('SN2015da',740)]-f[('SN2017hcc',740)]
    f['change_diff']=f['late_diff']-(f[('SN2015da',420)]-f[('SN2017hcc',420)])
    print(f.round(2).to_string())
    f.to_csv('results/rp_sensitivity.csv')
if __name__=='__main__':main()
