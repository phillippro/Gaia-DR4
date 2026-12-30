"""Transit-level diagnostics for the 60 shared image pairs."""
from double_image import read,write,verify,laws
import numpy as np
from collections import defaultdict
def index(x):
    d=defaultdict(list)
    for r in x:d[r['transit']].append(r)
    return d
def vec(q,k):return np.array([float(r[k]) for r in q])
def med(q,k):return float(np.median(vec(q,k)))
def combine():
    raw=index([x for x in read('scr83_duplicates.csv') if x['selected']==x['useA']==x['useB']=='1'])
    result=[];tot=[]
    s=[{r['transit']:r for r in read('scr83_'+a+'_scans.csv')} for a in 'AB']
    assert len(raw)==60 and set(raw)<=set(s[0]) and set(raw)==set(s[1])
    fits={tag:index(read('scr83_'+tag+'_fits.csv')) for tag in laws}
    for k,rows in sorted(raw.items(),key=lambda t:float(t[1][0]['day'])):
        a,b=(q[k] for q in s)
        code=[int(x['proc'])&15 for x in (a,b)]
        assert code==[4,4]
        delta=float(b['along'])-float(a['along'])
        std=float(np.std(vec(rows,'sep'),ddof=1))
        q=dict(transit=k,day=b['day'],nAF=len(rows),dipd=delta,rank=int(code[0]),disp=std,
            margin=med(rows,'cB'),projection=med(rows,'sep'),eA=med(rows,'eA'),eB=med(rows,'eB'))
        q['margin']=min(q['margin'],17-q['margin'])
        q['distance']=abs(q['projection'])/med(rows,'unit')
        q['difference']=q['projection']-delta
        q['inner']=int(q['margin']>=1.6 and q['distance']>=4.4)
        mean=[]
        for tag,p in fits.items():
            a=[t for t in p[k] if int(t['fit'])]
            m=tag+'_'
            q[m+'valid']=len(a)
            if len(a)<4:continue
            f=vec(a,'delta')
            q[m+'shift']=np.median(f)
            q[m+'sigma']=max(.30,1.253*max(1.4826*np.median(abs(f-np.median(f))),med(a,'error'))/np.sqrt(len(f)))
            for z in ['error','rho','dA','dB','ratio','gain']:q[m+z]=med(a,z)
            q[m+'rms']=np.std(f,ddof=1)
            mean.append(q[m+'shift'])
        q['variants']=len(mean)
        q['agreement']=np.ptp(mean) if len(mean)>=2 else ''
        q['repeatable']=int(len(mean)==4 and q['agreement']<=3)
        result.append(q)
    write('scr83_combined.csv',result)
    check=verify()
    for tag,p in fits.items():
        points=sum(p.values(),[])
        valid=[x for x in points if x['fit']=='1']
        scans=[v for v in result if tag+'_shift' in v]
        shift=vec(scans,tag+'_shift')
        q=dict(law=tag,n=len(points),good=len(valid),N=len(scans),n_inner=int(sum(r['inner'] for r in result)),
             n_agree=sum(r['repeatable'] for r in result),DIPD_rms=med(result,'disp'),sep_check=max(abs(vec(result,'difference'))),
             typical_delta=np.median(abs(shift)),q90_delta=np.quantile(abs(shift),.90),sigma=med(scans,tag+'_sigma'),
             rho=med(scans,tag+'_rho'),mean_signed=np.mean(shift*np.sign(vec(scans,'dipd'))),
             other_start=max(abs(float(x['start_diff'])) for x in valid if x.get('start_diff')),
             raw_fit_scatter=med(scans,tag+'_rms'),**check)
        tot.append(q)
        print(tag,q['N'],q['n_inner'],q['n_agree'],q['typical_delta'],q['other_start'])
    write('scr83_checks.csv',tot)
if __name__=='__main__':combine()
