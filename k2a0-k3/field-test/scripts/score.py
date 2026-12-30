"""Score all held-out visits using only training loss to choose a fit."""
from validate import ROOT, OUT, CACHE, m, np, sig, folds, json
import pandas as pd
from scipy.stats import spearmanr

def collect():
    rows=[]
    for file in sorted(CACHE.glob('*.npz')):
        mode,k,f,j=file.stem.split('_')
        k,f,j=map(int,(k,f,j))
        with np.load(file) as z:
            x=z['x']
            model=m.Model(k)
            mass=model.masses(x)
            b=z['b']
            fg=z['fg']
            cd=fg[2:].sum()
            amplitude=0 if k==3 else 1000*b[2]*cd*abs(mass[3]/mass[2:].sum()-fg[3]/cd)*(mass[2:].sum()*(x[-6]/365.2569)**2)**(1/3)
            assert np.array_equal(z['train'],folds!=f)
            assert np.isclose(float(z['test']),np.sum((z['diff'][folds==f]/sig[folds==f])**2))
            diag={key:float(z[key]) for key in ('chi','chi4','test','nfev','status','optimality')}
            star=dict(mode=mode,k=k,fold=f,start=j,filename=file.name,n_test=int((folds==f).sum()),
                      test4=np.sum((z['diff4'][folds==f]/sig[folds==f])**2),
                      max_shift_uas=1000*max(abs(z['diff4']-z['diff'])),mA=x[0],plx=b[2],
                      P_outer=x[model.O],P_AB=x[model.O+6],P_CD=x[-6] if k==22 else None,
                      e_CD=x[-5] if k==22 else None,cd_G=cd if k==22 else None,a_CD_uas=amplitude,**diag)
            if mode!='base':star.update(dict(zip(['s4','c4','s6','c6'],b[-4:])))
            rows.append(star)
    df=pd.DataFrame(rows)
    assert not df.duplicated(['mode','k','fold','start']).any()
    df.to_csv(OUT/'all_fits.csv',index=False)
    return df

def summary(choices,mode):
    q=choices[choices['mode']==mode]
    preds=pd.read_csv(OUT/'target.csv')[['transit_id','t','ang','gate','g10']].copy()
    preds['fold']=folds
    preds['sigma']=sig
    for k in [3,22]:
        preds[f'err{k}']=np.nan
        for f in range(5):
            row=q[(q.k==k)&(q.fold==f)].iloc[0]
            with np.load(CACHE/row.filename) as z:preds.loc[folds==f,f'err{k}']=z['diff'][folds==f]
        assert preds[f'err{k}'].notna().all()
        preds[f'loss{k}']=(preds[f'err{k}']/sig)**2
    preds['gain']=preds.loss3-preds.loss22
    preds['mode']=mode
    return preds

def metrics(p):
    return dict(n=len(p),chi3=p.loss3.sum(),chi22=p.loss22.sum(),delta=p.gain.sum(),
                rms3=1000*np.sqrt(np.mean(p.err3**2)),rms22=1000*np.sqrt(np.mean(p.err22**2)),
                med3=1000*p.err3.abs().median(),med22=1000*p.err22.abs().median(),
                wins=int((p.groupby('fold').gain.sum()>0).sum()))

def main():
    df=collect()
    modes=['base','field','free']
    assert len(df)==len(modes)*2*6*4
    tests={'best':df,'generic':df[df.start==-1],'chains':df[df.start>=0],'converged':df[df.status>0]}
    for j in range(3):tests[f'seed{j}']=df[df.start==j]
    groups=['mode','fold','k']
    rows=[];byfold=[];pred=[];sens=[]
    for label,sample in tests.items():
        best=sample.loc[sample.groupby(groups).chi.idxmin()].copy()
        if label=='best':
            best.to_csv(OUT/'chosen.csv',index=False)
            print('chosen caps',best[best.status==0].filename.tolist())
            print(best[best.fold==-1][['mode','k','start','chi','P_CD','a_CD_uas','s4','c4','s6','c6']].to_string(index=False))
        for mode in modes:
            ss=best[(best['mode']==mode)&(best.fold>=0)]
            if len(ss)!=10:continue
            p=summary(best,mode)
            row=dict(selection=label,mode=mode,caps=sum(ss.status==0),**metrics(p))
            row['delta4']=ss.loc[ss.k==3,'test4'].sum()-ss.loc[ss.k==22,'test4'].sum()
            rows.append(row)
            if label!='best':continue
            pred.append(p)
            for f,part in p.groupby('fold'):
                row22=ss[(ss.k==22)&(ss.fold==f)].iloc[0]
                byfold.append(dict(mode=mode,fold=f,tmin=part.t.min(),tmax=part.t.max(),P_CD=row22.P_CD,
                              start22=row22.start,**metrics(part)))
            for name,part in [('gate10',p[p.gate==10]),('other',p[p.gate!=10]),('pure10',p[p.g10>.999999]),
                              ('early',p.iloc[:58]),('late',p.iloc[58:])]:
                sens.append(dict(mode=mode,subset=name,**metrics(part)))
    pd.DataFrame(rows).to_csv(OUT/'scores.csv',index=False)
    pd.DataFrame(byfold).to_csv(OUT/'folds.csv',index=False)
    pd.concat(pred).to_csv(OUT/'predictions.csv',index=False)
    pd.DataFrame(sens).to_csv(OUT/'subsets.csv',index=False)
    shared=pd.read_csv(OUT/'shared.csv')
    rows2=[]
    for name in ['all','tight','gate']:
        n=shared[name+'_n']
        med=shared[name+'_med']
        for mode in modes:
            for k in (3,22):
                chosen=pd.read_csv(OUT/'chosen.csv')
                row=chosen[(chosen['mode']==mode)&(chosen.k==k)&(chosen.fold==-1)].iloc[0]
                with np.load(CACHE/row.filename) as z:diff=z['diff']
                ok=n>=3
                rho=spearmanr(diff[ok],med[ok])[0] if ok.sum()>3 else np.nan
                rows2.append(dict(references=name,k=k,mode=mode,n_ge3=sum(ok),n_any=sum(n>0),
                                  med_n=n.median(),rho=rho))
    pd.DataFrame(rows2).to_csv(OUT/'coincidence.csv',index=False)
    print(pd.DataFrame(rows).round(2).to_string(index=False))
    print(pd.DataFrame(byfold).round(2).to_string(index=False))
    print(pd.DataFrame(sens).round(2).to_string(index=False))

if __name__=='__main__':main()
