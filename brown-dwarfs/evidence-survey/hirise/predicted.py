"""Compare measured cross-correlations to the Gaia-anchored companion predictions.
A lag comparison and control comparison only, not a calibrated RV detection statistic.
"""
import numpy as np,csv
from pathlib import Path
D=Path(__file__).resolve().parent
def read(p):
    with open(p) as f:return list(csv.DictReader(f))
vel=.75*np.arange(-480,481)
def means(v):
    return [np.mean([float(r[key])/1000. for r in v]) for key in ('B16','B50','B84')]
def assess():
    a=read(D.parent/'tables'/'velocity_supp_1.csv')
    b=read(D.parent/'tables'/'paired_hirise.csv')
    pred={}
    for tag in ['apr4','apr5']:
        pred[tag]=means([r for r in a if r['model']=='0' and r['obs']==tag])
    for tag,t in [('early24',60544.15),('sepB',60929.07)]:
        pred[tag]=means([r for r in b if r['model']=='M0' and abs(float(r['mjd'])-t)<.2])
    cases=list(pred)+['apr45','both206']
    R=[];save={}
    for key in cases:
        tags=[key] if key in pred else (['apr4','apr5'] if key=='apr45' else ['early24','sepB'])
        arrays=[]
        for tag in tags:
            with np.load(D/(tag+'_cc.npz')) as zz:arrays.append(dict(zz))
        names=[a for a in arrays[0] if a.startswith('bt') and a.endswith('_0')]
        for lab in names:
            nf=sum(a.startswith(lab[:-1]) for a in arrays[0])
            rows=[]
            for fib in range(nf):
                scores=[]
                for tag,z in zip(tags,arrays):
                    chi=z[lab[:-1]+str(fib)]
                    y=np.interp(vel+pred[tag][1],vel,chi,left=np.nan,right=np.nan)
                    scores.append(y)
                score=np.mean(scores,axis=0)
                off=(abs(vel)>=75)&(abs(vel)<325.)
                center=np.median(score[off]);raw=1.4826*np.median(abs(score[off]-center))
                norm=(score-center)/raw
                # Off-signal lag windows from the same spectrum are a diagnostic
                # only. They are correlated and not guaranteed to be exchangeable.
                local=abs(vel)<=5.
                out=[np.max(norm[abs(vel-v)<=5.]) for v in np.r_[np.arange(-310.,-78.,12.),np.arange(82.,315.,12.)]]
                a=np.where(local)[0];i=a[norm[a].argmax()]
                b1=np.where(abs(vel)<100.)[0];j=b1[norm[b1].argmax()]
                q=dict(experiment=key,template=lab[:-2],fibre=fib,anchor=pred[tags[0]][1] if len(tags)==1 else '',
                        expected=norm[len(vel)//2],best_local=norm[i],local_dv=vel[i],radius=5.,
                        high_off=sum(a>=norm[i] for a in out),n_off=len(out),highest=norm[j],peak_dv=vel[j],
                        raw_mad=raw)
                rows.append(q)
                if fib==0:save[key+'_'+lab[:-2]]=norm
            rows[0]['controls_higher']=sum(q['best_local']>=rows[0]['best_local'] for q in rows[1:])
            rows[0]['n_other']=len(rows)-1
            R.extend(rows)
        print(key,len(names),nf)
    with (D/'expected.csv').open('w') as f:
        w=csv.DictWriter(f,list(R[0]));w.writeheader();w.writerows(R)
    np.savez_compressed(D/'expected.npz',vel=vel,**save)
if __name__=='__main__':assess()

