"""Two reserved GRAVITY visits and six CRIRES+ visits, linked by posterior draw."""
from robust_summary import *
import numpy as np,hashlib
sys.path.insert(0,str(D/'spectral'))
from score_joint import paired
def percentile(x,w):
    a=x.argsort()
    return np.interp([.05,.16,.5,.84,.95],np.cumsum(w[a])-.5*w[a],x[a])
def stats(d,col,x,w):
    for q,t in zip(percentile(x,w),('05','16','50','84','95')):d[col+t]=q
def corr(x,y,w):
    a=x-x@w;b=y-y@w
    return (a*b@w)/np.sqrt((a*a@w)*(b*b@w))
def run():
    raw=stack('spectral/joint_future_*_[0-9][0-9].csv')
    held=read('spectral/future_release.csv')
    exact=read('results/cd_average.csv')
    if (D/'results/cd_unique.csv').exists():
        exact.extend(dict(data=a['data'].replace('seg','union'),priorA='0.5',n='7',lnB=a['ln24'])
              for a in read('results/cd_unique.csv') if a['case']=='continue' and a['pA']=='0.5' and a['n_law']=='7')
    tab=[];files=[];s=[];powr=[]
    for (v,),g in group(raw,'data').items():
        checks=stack('spectral/sky_future_'+v+'_[0-9].csv')
        if not checks or len(g)!=240:continue
        assert max(floats(checks,'epoch_error'))<2.e-6 and max(floats(g,'check'))<2.e-7
        for i in range(4):
            q=[r for r in checks if int(r['rep'])==i]
            assert len(set(r['source'] for r in q))==1
            item=D/'spectral'/('sky_future_%s_%d.npz'%(v,i))
            assert sum(int(r['n']) for r in q)==4096
            files.append(dict(data=v,rep=i,file=str(item.relative_to(D)),bytes=item.stat().st_size,
              sha256=hashlib.sha256(item.read_bytes()).hexdigest(),rv_source=q[0]['source'],draws=4096,
              match_error=max(floats(q,'epoch_error')),forecast_error=max(floats(q,'rv_check'))))
        z=[]
        for b in [0,1]:
            a=paired(v,b)
            z.append(a['Z'])
            w=np.exp(a['lw']);assert abs(w.sum()-1.)<1.e-10
            a['wide']=a['sky']-a['moon']+a['star']
            for j in range(3):
                def fn(array):return array[:,j] if j in (0,1) else array[:,1]-array[:,0]
                k=dict(data=v,B=b,date=held[j]['date'][:10] if j<2 else 'difference',n=len(w),lnZ=z[-1])
                x=fn(a['sky']);assert x.shape==(len(w),2)
                E,N=x.T
                stats(k,'E',E,w);stats(k,'N',N,w)
                if j==2:
                    for h in ['wide','star','moon']:
                        L=fn(a[h])
                        for l,key in enumerate('EN'):stats(k,h+key,L[:,l],w)
                        stats(k,h+'_norm',np.linalg.norm(L,axis=1),w)
                k.update(meanE=w@E,meanN=w@N,sdE=np.sqrt(w@(E-w@E)**2),sdN=np.sqrt(w@(N-w@N)**2),rho=corr(E,N,w))
                tab.append(k)
        ref=[p for p in exact if p['data']==v and p['priorA']=='0.5' and p['n']=='7']
        assert len(ref)==1 and abs(z[1]-z[0]-float(ref[0]['lnB']))<2.e-5
        for (case,sd),rows in group(g,'case sd').items():
            q=dict(data=v,case=case,sd=sd,formal=rows[0]['formal'],per_class=sum(int(t['n']) for t in rows)//3)
            contrast=[]
            for key in ['RV','sky','joint']:
                h=sorted([r for r in rows if r['channel']==key],key=lambda x:x['split'])
                assert len(h)==4 and all(int(r['split'])^1==int(r['test']) for r in h)
                stats0=dict(data=v,case=case,sd=sd,formal=q['formal'],channel=key,folds=4,per_class=q['per_class'])
                join(stats0,h,'balanced specificity sensitivity AUC true_strong false_strong lower_tail log_gain low50 low10 brier min_ess50')
                stats0['maxerr']=max(floats(h,'check'));s.append(stats0)
                for x in ('balanced','true_strong','false_strong','low50','low10','min_ess50','log_gain'):
                    q[key+'_'+x]=stats0[x+'_mid']
                if key!='sky':contrast.append(floats(h,'balanced'))
            diff=np.subtract(*contrast[::-1])
            q.update(increment_lo=min(diff),increment_mid=median(diff),increment_hi=max(diff))
            join(q,h,'dependence depend95 delta_LL changed')
            q['low_support']=int(q['joint_low50']>.25 or q['joint_low10']>.1)
            powr.append(q)
    summary('cd_joint_future_files',files)
    summary('cd_joint_positions',tab)
    summary('cd_joint_power',s)
    summary('cd_joint_increment',powr)
if __name__=='__main__':run()
