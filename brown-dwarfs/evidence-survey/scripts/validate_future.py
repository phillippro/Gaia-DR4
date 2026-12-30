"""Small predictive checks and a hash manifest of the frozen CD-35 forecast files."""
from robust_summary import *
import hashlib
import numpy as np
sys.path.insert(0,str(D/'spectral'))
from score_correlated import covariance
def build():
    S=D/'spectral';manifest=[];out=[];compare=[]
    tr=read('results/cd_average.csv')
    if (D/'results/cd_unique.csv').exists():
        tr.extend(dict(data=a['data'].replace('seg','union'),priorA='0.5',n='7',lnB=a['ln24'])
              for a in read('results/cd_unique.csv') if a['case']=='continue' and a['pA']=='0.5' and a['n_law']=='7')
    for v in ('pub','seg90','segBT','raw','rawseg90','rawsegBT','union90','unionBT','rawunion90','rawunionBT','rawsegSpline','rawunionSpline'):
        fn='spectral/prediction_power_'+v+'.csv'
        if not (D/fn).exists():continue
        f=stack('spectral/continuation_future_'+v+'_*.csv')
        files=sorted(S.glob('continuation_future_'+v+'_*.npz'));assert len(files)==4
        for path in files:
            with np.load(path) as z:
                assert np.max(np.abs(z['t']-np.array([float(r['bjd']) for r in read('spectral/future_spectra.csv') if r['role']=='future'])))<1.e-7
                for j in range(2):
                    a=covariance(z,j);assert a.shape==(2048,6,6)
                    assert np.all(np.linalg.eigvalsh(a)>0.)
                    assert np.all((z['model'+str(j)]>=2)==bool(j))
            manifest.append(dict(data=v,file=str(path.relative_to(D)),size=path.stat().st_size,sha256=hashlib.sha256(path.read_bytes()).hexdigest()))
        x,=[s for s in tr if s['data']==v and int(s['n'])==7 and float(s['priorA'])==.5]
        L={}
        for j in (0,1):
            r=[a for a in f if int(a['model'])//2==j]
            g=group(r,'rep')
            assert len(g)==4 and all(sum(floats(z,'draws'))==2048 for z in g.values())
            L[j]=lse([float(z[0]['group_lnz']) for z in g.values()])-log(4.)
        assert abs(L[1]-L[0]-float(x['lnB']))<1.e-6
        for (tag,),g in group(read(fn),'case').items():
            assert set(r['fold'] for r in g)=={'0','1'}
            a=dict(data=v,case=tag,formal=g[0]['formal'],rank=g[0]['rank'],n_class=sum(floats(g,'n_class')))
            join(a,g,'specificity sensitivity balanced AUC null_logfactor B_logfactor new_B_gt10 wrong_B_gt10 mc_se low_supp_true')
            compare.append(a)
        out+=read('spectral/predicted_contrasts_'+v+'.csv')
    summary('cd_frozen',manifest);summary('cd_forecasts',out);summary('cd_discrimination',compare)
if __name__=='__main__':build()
