"""Separate the projected-amplitude contrast from changes of the strongest blind peak."""
from study import *
from target_checks import harmonics
from transfer import summaries
from colour import adapted
def projected(stars,batch,names):
    logs=[]
    curves=[]
    for s in stars:
        B=wave(s.a,GRID)
        Q=project(s.X)
        M=np.eye(len(s.X))-Q@Q.T
        Qp=project(M@B).transpose(0,2,1)
        U=wave(s.a,P)
        Fp=project(M@U).transpose(0,2,1)
        X=s.X[:,:4]
        N=np.eye(len(s.X))-project(X)@project(X).T
        pm=N@s.X[:,4]
        eta=np.sum((project(N@U).transpose(0,2,1)@pm)**2,axis=1)/(pm@pm)
        leak=np.sum((Fp@np.ones(len(Q)))**2,axis=1)/(np.ones(len(Q))@M@np.ones(len(Q)))
        for m,method in enumerate(METHODS):
            b=np.stack([adapted(s,m,n) for n in names])
            bias=s.corr(b)
            y=s.y[:,m]-bias
            r=y@M
            v=np.sum((Qp@y.T)**2,axis=1).T/np.sum(r*r,axis=1)[:,None]
            v0=np.sum((Fp@y.T)**2,axis=1).T
            C=np.sqrt(np.maximum(v0,0)/len(Q))
            G=C[0]-C
            template=np.linalg.norm((Fp@bias.T),axis=1).T/np.sqrt(len(Q))
            for j,name in enumerate(names):
                per=GRID[v[j].argmax()]
                measure=dict(source_id=s.sid,hip_id=s.hip,side=s.st.split,method=method,model=name,
                       peak=per,power=v[j].max(),near30=int(abs(per-Y)<=30),near2pct=int(abs(per/Y-1)<=.02),
                       near385=int(abs(per/385.2-1)<=.02),contrast=G[j,1]-.5*(G[j,0]+G[j,2]),
                       amplitude=C[j,1],suppression=G[j,1],projection=template[j,1],
                       parallax_fraction=eta[1],leak385=leak[1],leak160=leak[0],leak642=leak[2],
                       max_pure_bias=template[j,1])
                assert abs(G[j,1])<=template[j,1]+1.e-5
                logs.append(measure)
                if method=='median':
                    curves.append((name,v[j]))
        # Scrutinize K35 separately and do not use it to optimize the prescription.
        D=np.c_[s.X,harmonics(s)]
        j=names.index('visits')
        for m,method in enumerate(METHODS):
            b=adapted(s,m,'visits')
            err=errors(s.held(),s,b,m)
            e35=errors(s.held(harmonics(s)),s,b,m)
            eorbit=errors(s.held(U[1]),s,b,m)
            eplus=errors(s.held(np.c_[harmonics(s),U[1]]),s,b,m)
            row=next(l for l in logs[-2*len(names):] if l['method']==method and l['model']=='visits')
            row.update(cv5=rms(err),cv_k35=rms(e35),cv_orbit=rms(eorbit),cv_both=rms(eplus))
    data=pd.DataFrame(logs)
    store_table(batch+'_periods',data)
    rows=[]
    for (m,k),f in data.groupby(['method','model']):
        base=data[(data.method==m)&(data.model=='raw')].set_index('source_id').loc[f.source_id]
        counts={}
        for col in ['near30','near2pct','near385']:
            diff=base[col].values-f[col].values
            counts.update({col:int(f[col].sum()),col+'_removed':int((diff>0).sum()),
                           col+'_new':int((diff<0).sum()),col+'_paired_p':sign_test(diff)['sign_p']})
        row=dict(method=m,model=k,n=len(f),median_385=f.amplitude.median(),
                median_contrast=f.contrast.median(),med_projection=f.projection.median(),median_suppression=f.suppression.median(),
                median_eta=f.parallax_fraction.median(),median_leak=f.leak385.median(),**counts)
        if k=='visits':
            row.update(k35_gain=(f.cv5-f.cv_k35).median(),k35_better=(f.cv5>f.cv_k35).sum(),
                       orbit_gain=(f.cv5-f.cv_orbit).median(),both_gain=(f.cv_k35-f.cv_both).median())
        rows.append(row)
    z=pd.DataFrame(rows)
    store_table(batch+'_peaks',z)
    spectra=[]
    for name in names:
        w=np.stack([c for k,c in curves if k==name])
        spectra.append(pd.DataFrame(dict(model=name,days=GRID,median=np.median(w,axis=0),
                  lower=np.quantile(w,.25,axis=0),upper=np.quantile(w,.75,axis=0))))
    store_table(batch+'_spectra',pd.concat(spectra,ignore_index=True))
    print(z[z.method=='median'][['model','n','median_385','median_contrast','near30','near2pct','near385','k35_better']].round(2).to_string(index=False))
    return data

if __name__=='__main__':
    a=projected(cohort(),'adjacent',NAMES)
    b=table('per_star')
    pair=a.merge(b[['source_id','model','method','contrast']],on=['source_id','model','method'],validate='one_to_one')
    close(pair.contrast_x.values,pair.contrast_y.values,1.e-5)
    if '--outer' in sys.argv:
        from outer_archive import outer_stars
        projected(outer_stars(),'outer',NAMES+['interaction'])

