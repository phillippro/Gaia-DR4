"""Compare like data with like data for the additional resolved pairs.
The light estimates etc. here are typical repeated-fit medians. The separately
prepared posterior file integrates over replicates in evidence units.
"""
from robust_summary import *
import numpy as np,json
names=['none','A','B','AB','binaryB','A_binaryB','binaryA','m13B']
def mean(x):return lse(x)-log(len(x))
def joined():
    f=stack('wide/fit_*.csv')
    f.extend(dict(a,pair='al189') for a in stack('al189/fit_*.csv') if not a['tag'].startswith(('cv','kc')))
    fits={};rows=[];parameters=[]
    for (n,t,m),g in sorted(group(f,'pair tag model').items()):
        j=int(m)
        assert all(r['name']==names[j] for r in g)
        r={int(a['rep']):a for a in g}
        assert len(r)==len(g)
        if len(r)<2:continue
        z=[float(a['logz']) for a in g]
        h=dict(pair=n,tag=t,model=m,name=names[j],n=len(g),logz=mean(z),
               zmin=min(z),zmax=max(z),span=np.ptp(z),miness=min(floats(g,'ess')),error=max(floats(g,'error')),
               peak=max(floats(g,'peak')))
        for k in g[0]:
            if k.endswith('_50'):
                x=k[:-3]
                if x+'_05' not in g[0]:continue
                quantile={'q'+s:median(floats(g,x+'_'+s)) for s in ['05','16','50','84','95']}
                parameters.append(dict(pair=n,tag=t,model=j,name=names[j],parameter=x,
                    **quantile,midmin=min(floats(g,k)),midmax=max(floats(g,k))))
                if x in ('J_A','J_B','J_RV','JskyA','JskyB','pi','mA','mB','PB','PA','eB','alphaB','KA','KB','lightG','lightK','qB','chi'):h[x]=quantile['q50']
            elif k.startswith(('p28','p39','p78','p300','p445','p650','below','f650','f705')):
                h[k]=median(floats(g,k))
        rows.append(h);fits.setdefault((n,t),{})[j]=(h,r)
    summary('wide_fits',rows);summary('wide_intervals',parameters)
    return fits
def compare():
    res=[];scores=[];runs=[]
    choices={'B0':[(2,),(0,)],'A0':[(1,),(0,)],'AB_A':[(3,),(1,)],
        'B_mixed':[(2,3),(0,1)],'AB_B':[(3,),(2,)],'binaryB0':[(4,),(0,)],
        'binaryB_mixed':[(4,5),(0,1)],'binaryB_onA':[(5,),(1,)],'binaryA0':[(6,),(0,)],
        'binaryB_binaryA':[(4,),(6,)],'binaryB_B':[(4,),(2,)],'m13B0':[(7,),(0,)],
        'binaryB_m13B':[(4,),(7,)]}
    for (n,t),db in sorted(joined().items()):
        row=dict(pair=n,tag=t)
        for key,(x,y) in choices.items():
            if not set(x+y).issubset(db):continue
            ids=sorted(set.intersection(*[set(db[j][1]) for j in x+y]))
            if len(ids)<2:continue
            def getz(k,i):return float(db[k][1][i]['logz'])
            def score(z,ii):return mean([getz(k,i) for i in ii for k in z])
            a,b=score(x,ids),score(y,ids)
            values=[score(x,[i])-score(y,[i]) for i in ids]
            lo,hi=min(values),max(values)
            rep=dict(pair=n,tag=t,contrast=key)
            for i,v in zip(ids,values):runs.append(dict(**rep,rep=i,ln=v))
            rec=dict(**rep,n=len(values),ln=a-b,lo=lo,hi=hi,BF=exp(a-b) if abs(a-b)<685 else '',
                err=max(db[k][0]['error'] for k in x+y),ess=min(db[k][0]['miness'] for k in x+y),
                spanhigh=max(db[k][0]['span'] for k in x+y),span=hi-lo)
            rec['flag']=int(hi-lo>.8 or rec['spanhigh']>.8 or rec['ess']<500. or rec['n']<3)
            scores.append(rec)
            row['L_'+key]=a-b;row['BF_'+key]=rec['BF']
        if len(row)>2:res.append(row)
    summary('wide_odds',res);summary('wide_contrasts',scores);summary('wide_replicates',runs)
    # Changes in odds compare full versus reduced sets only where the
    # measurement prior remains the same in the data that they have in common.
    update=[]
    for (n,h),g in group(scores,'pair contrast').items():
        b={a['tag']:a for a in g}
        ref='base' if n=='al189' else 'full'
        for richer,less,note in [(ref,'gaia','Ks' if n=='al189' else 'velocities and available imaging'),
                                 ('paw','gaia','Ks pawprints'),(ref,'noB','B radial velocity'),
                                 (ref,'dropA','A radial velocities'),(ref,'irfree','IR relative data'),
                                 ('hip',ref,'Hipparcos'),(ref,'primary','extra RV instrument')]:
            if richer not in b or less not in b:continue
            if n=='g1048' and less=='primary':continue
            j,k=b[richer],b[less]
            u=j['ln']-k['ln']
            update.append(dict(pair=n,contrast=h,added=note,richer=richer,reduced=less,ln=u,
                                BF=exp(u) if abs(u)<680 else '',lo=j['lo']-k['hi'],hi=j['hi']-k['lo'],flag=max(j['flag'],k['flag'])))
    summary('wide_updates',update)
def checks():
    tests=[];summary('wide_gaia', [dict(r,pair=n) for n in ('al189','k1','g1048','m1510')
          for r in read(('' if n=='al189' else 'wide/')+n+'/replay.csv')])
    for n in ('al189','k1','g1048','m1510'):
        d=D/('' if n=='al189' else 'wide')/n
        for m in ['linear','radial']:
            r=json.loads((d/m/'summary.json').read_text())
            h=next(v for v in r.values() if isinstance(v,dict) and 'trials' in v)
            for name in ('target','joint'):
                tests.append(dict(pair=n,sky=m,fit=name,nref=r['reference']['transits'],ntarget=r['target']['transits'],
                            parallax=r['shared_parallax_mas'],ntrial=h['trials'],**h[name]))
    summary('wide_screen',tests)
if __name__=='__main__':compare();checks()
