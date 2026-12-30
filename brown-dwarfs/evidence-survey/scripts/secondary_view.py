"""Compare alternate CD−35 2722 orbit families on identical 22-night data.

The denominator of an added inner component shares the outer shape and
period range. F changes a prior, so its comparison uses a separate column.
No dynamical cuts are applied to the original evidence integrals.
"""
from robust_summary import *
from itertools import combinations
import numpy as np
root='spectral/profiles/'
def labels(rows,keys):
    q=group(rows,keys)
    assert all(len(g)==1 for g in q.values()),keys
    return {k:g[0] for k,g in q.items()}
def compare():
    odds=stack(root+'additional_[!p]*.csv')
    post=stack(root+'additional_post_*.csv')
    if not odds:return
    table=labels(odds,'shape model law rep')
    stats=labels(post,'shape model law rep')
    main=[];laws=[];pairs=[]
    for key,row in sorted(table.items()):
        shape,typ,law,rep=key
        ref={'CC':'C','EC':'E','C':'E','E':'C','F':'F'}[typ]
        if typ in ('C','E','CC','EC') and (shape,ref,law,rep) not in table:continue
        refrow=table[shape,ref,law,rep]
        if typ!='F':
            assert abs(float(row['ln_null'])-float(refrow['ln_null']))<1.e-6
        # ln_default is the default satellite/null log ratio. ln_relative
        # compares the alternative satellite to that default.
        diff=float(row['ln_relative']) if typ=='F' else float(row['ln_sat'])-float(refrow['ln_sat'])
        if typ=='F':assert abs(diff-(float(row['ln_mixed'])-float(row['ln_default'])))<1.e-8
        x=dict(response=shape,family=typ,ref=ref if typ!='F' else 'default',law=law,rep=rep,
               ln_ratio=diff,ratio=exp(diff))
        x.update({k:row[k] for k in ['mixed','B0','ABA','default','relative','ln_sat','ln_null','min_ess','max_error']})
        laws.append(x)
        if law!='mix' or rep!='mix':continue
        u=stats[key]
        q={k:u.get(k,'') for k in ['ratio2','short87','pair','inner100','passing','crossing','peak170','alias','gt05','gt1','ess','max_w']}
        for nam in ('Pb','eb','Kb','ms','alphaB','Pin','Kin','jacobi_minner','Pratio','spacing','slopeOdd','slopeEven','Jb'):
            for frac in ['16','50','84']:q[nam+frac]=u.get(nam+frac,'')
        if len(typ)==2:
            k=(shape,'EC' if typ=='CC' else 'CC','mix','mix')
            # Equal conditional mass for C and E and equal mass for CC and EC.
            if k in table and (shape,k[1][0],law,rep) in table and typ=='CC':
                dedup=[]
                for t in ['C','E','CC','EC']:
                    dedup.append(float(table[shape,t,law,rep]['ln_sat']))
                pairs.append(dict(response=shape,ln_2over1=lse(dedup[2:])-lse(dedup[:2]),
                    two_over_one=exp(lse(dedup[2:])-lse(dedup[:2])),
                    one_over_zero=exp(lse(dedup[:2])-log(2)-float(row['ln_null'])),
                    two_over_zero=exp(lse(dedup[2:])-log(2)-float(row['ln_null'])),
                    E_given_one=exp(dedup[1]-lse(dedup[:2])),EC_given_two=exp(dedup[3]-lse(dedup[2:]))))
        main.append(dict(**x,**q))
    for x in main:
        def relevant(z):
            return z['response']==x['response'] and z['family']==x['family']
        a=[r for r in laws if relevant(r) and r['rep']!='mix' and r['law']=='mix']
        b=[r for r in laws if relevant(r) and r['rep']=='mix' and r['law']!='mix']
        assert len(a)>=2 and len(b)==7
        x['n_reps']=len(a)
        for pre,h in [('repeat',a),('law',b)]:
            for col in ('ratio','mixed'):
                x[pre+'_'+col+'_lo']=min(floats(h,col))
                x[pre+'_'+col+'_hi']=max(floats(h,col))
    summary('cd_orbit_alternatives',main)
    summary('cd_orbit_repeats',laws)
    summary('cd_number',pairs)

def local():
    d=root+'mutual/fits/'
    # Use the 23 literature nights throughout, separately from the 22-night evidence.
    selected=read(d+'compared.csv')
    v=read(d+'velocities.csv')
    for q in selected:
        rows=[x for x in v if x['key']==q['key'] and x['forecast']=='0']
        assert len(rows)==23 and abs(sum((float(x['residual'])/np.hypot(float(x['error']),2.014))**2 for x in rows)-float(q['chi']))<.03
    dates=sorted({r['day'] for r in v if r['forecast']=='1'})
    assert len(dates)==6
    alt=group(stack(d+'local_*.csv'),'key years scale')
    out=[];forecast=[];contrasts=[]
    for q in selected:
        key=q['key']
        a=[r for r in v if r['key']==key and r['forecast']=='1']
        assert [r['day'] for r in a]==dates
        for (k,yr,scale),rows in sorted(alt.items()):
            if k!=key or scale=='0.0':continue
            n=int(rows[0]['n'])
            if len(rows)!=n:continue
            assert sorted(int(x['ix']) for x in rows)==list(range(n))
            good=[r for r in rows if r.get('fit')=='1']
            both=[r for r in good if r.get('both')=='1'] if key!='single' else good
            clean=[r for r in both if r.get('encounters')=='0']
            meta=dict(key=key,scale=scale,dt=yr)
            out.append(dict(**meta,n_total=n,n_in=sum(floats(rows,'allowed')),n_reach=sum(floats(rows,'reached')),
                n_close_fit=len(good),n_both=len(both) if key!='single' else '',n_clean=len(clean) if key!='single' else '',
                n_in_forecast=len(both),chi0=q['chi'],npar=q['nvar'],Pout=q['P'],Pin=q['Pin'],Kout=q['K'],Kin=q['Kin']))
            if not both:continue
            W=np.array([[float(r['V'+str(i)]) for i in range(6)] for r in both])
            assert np.max(abs(W.mean(axis=1)))<.0001
            m=np.array([float(r['contrast']) for r in a])
            for i,day in enumerate(dates):
                lo,med,hi=np.percentile(W[:,i],[16,50,84])
                forecast.append(dict(**meta,n=len(both),day=day,nominal=m[i],p16=lo,p50=med,p84=hi))
            for i,j in combinations(range(6),2):
                lo,med,hi=np.percentile(W[:,j]-W[:,i],[16,50,84])
                contrasts.append(dict(**meta,n=len(both),day0=dates[i],day1=dates[j],nominal=m[j]-m[i],p16=lo,p50=med,p84=hi))
    long=stack(d+'long_*.csv')
    summary('cd_local',out)
    summary('cd_local_forecast',forecast)
    summary('cd_local_contrasts',contrasts)
    summary('cd_long',long)
    summary('cd_local_fits',selected)
if __name__=='__main__':
    compare()
    local()

