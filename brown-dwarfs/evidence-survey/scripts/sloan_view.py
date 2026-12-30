"""Check injection of infrared constraints into five distinct resolved pairs.

Mixture denominators are normalized by the surviving prior volume. Verify
the change in each model against independent nested posterior predictions.
Separate scatter across scrambles from the spread due to the two nuisance
posteriors, which are reused across alternating runs.
"""
from infrared_view import rows,bound,labels,group,key,summary,read,probs,leaveout,scatter,floats,lse,exp,sqrt,stdev
from math import log
import sys,numpy as np
SET='key case mode support method'
def pool(u,w):
    return lse(np.array(u)+np.log(w))-log(sum(w))
def stats(r,g,signals,name,a,b):
    w=np.array(floats(g,'used'))
    x=np.array(floats(g,a));y=np.zeros_like(x)if b is None else np.array(floats(g,b))
    idx=np.array(floats(g,'chain'))==0
    total=pool(x,w)-pool(y,w)
    r['ln_'+name]=total;r['BF_'+name]=exp(total)
    r['jack_'+name]=scatter(leaveout((x+np.log(w)).tolist())-leaveout((y+np.log(w)).tolist()))
    z=[pool(x[ii],w[ii])-pool(y[ii],w[ii])for ii in (idx,~idx)]
    r['split_'+name]=abs(z[0]-z[1])
    r['flag_'+name]=int(r['jack_'+name]>.08 or r['split_'+name]>.15 or r[a+'_flag'] or (b and r[b+'_flag']) or 0)
    r['min_'+name]=min(x-y);r['max_'+name]=max(x-y)
def run(n=10):
    tag='fieldJoint'
    c=rows(tag,'checks');m=rows(tag,'mass');a=rows(tag,'terms');f=rows(tag,'bank')
    o={r['id']:r for r in read('results/overview.csv')}
    assert len(c)==5*3*n and len({r['seed']for r in c})==5*n
    for k in ('quad','offset','jitter','baseline','Gaia_check','geometry'):bound(c,k,2.e-6)
    bound(f,'err',3.e-6)
    for r in c:
        k=r['key'];t=o[k]
        assert r['A_epochs']==t['Gaia_A']and r['B_epochs']==t['Gaia_B']
        assert int(r['nIR'])==dict(w11=6,w32=3,w28=2,lp465=5,futau=3)[k]
        assert int(r['flags'])==(2 if k=='futau'else 0)
        assert int(r['chain'])==int(r['rep'])%2
    st=[];summary_rows=[];change=[];regions=[];audit=[];post=[]
    for lab,g in labels(a,SET):
        assert len(g)==n and len(set(x['rep']for x in g))==n
        trial=lab['mode']=='twin'
        members=['A','B']if trial else ['A','B','both']
        d=dict(**lab,reps=n,N=sum(int(x['n']) for x in g),total=sum(int(x['used'])for x in g))
        for k in ('A_epochs','B_epochs','nrv','pairs','images','mass_A','mass_B','min_A','min_B','max_A','max_B'):d[k]=g[0][k]
        d['caution']=dict(w32='close image',futau='two flagged visits',lp465='one low S/N visit').get(lab['key'],'')
        tests=[('A0','A',None),('B0','B',None),('BA','B','A')]
        if not trial:tests+=[('AB0','both',None),('AB_A','both','A'),('AB_B','both','B')]
        for k in members:
            w=probs([log(float(x['used']))+float(x[k])for x in g])
            d[k+'_ess']=1./sum(w*w/floats(g,k+'_ess'))
            d[k+'_max']=max(w*floats(g,k+'_peak'))
            d[k+'_worst']=min(floats(g,k+'_ess'))
            d[k+'_flag']=int(d[k+'_worst']<100 or d[k+'_max']>.02 or max(floats(g,k+'_peak'))>.1)
            for t in (k+'_mA',k+'_mB',k+'_below',k+'_span'):
                if len(floats(g,t)):d[t]=w@floats(g,t)
        for label,i,j in tests:stats(d,g,members,label,i,j)
        if not trial:
            d['mix']=(d['BF_B0']+d['BF_AB0'])/(1.+d['BF_A0'])
            d['range_low']=min(d['BF_B0'],d['BF_AB_A'])
            d['range_high']=max(d['BF_B0'],d['BF_AB_A'])
            assert d['range_low']-1.e-10<=d['mix']<=d['range_high']+1.e-10
        summary_rows.append(d)
    ref={key(d,SET):d for d in summary_rows}
    assert len(ref)==((18*4+19)*6)
    for d in summary_rows:
        k,case,mode,support,method=key(d,SET)
        ga=ref[k,case,mode,support,'gaia']
        if method!='astro':assert abs(ga['BF_B0']-d['BF_B0'])<1.e-8
        if method=='gaia' and mode=='native' and support=='full':
            for v in ('A0','B0','AB_A'):
                baseline=float(o[k][v])
                audit.append(dict(key=k,case=case,test=v,previous=baseline,replay=d['BF_'+v],
                    delta=d['ln_'+v]-log(baseline),jack=d['jack_'+v],chains=d['split_'+v]))
        if support=='clear'and method in ['gaia','cal','season','pixel_width','free','night']:
            st.append({b:d.get(b,'')for b in 'key case mode method A_epochs B_epochs pairs images nrv BF_A0 BF_B0 BF_BA BF_AB_A mix jack_A0 jack_B0 jack_BA jack_AB_A split_A0 split_AB_A flag_A0 flag_B0 flag_BA flag_AB_A caution'.split()})
        if method!='gaia':
            ch=dict(key=k,case=case,mode=mode,support=support,method=method,
                predictive=int(method not in ('astro','detached','without_RVS')))
            for v in ('A0','B0','BA','AB_A','AB0'):
                if 'ln_'+v not in d:continue
                ch[v]=exp(d['ln_'+v]-ga['ln_'+v]);ch['flag_'+v]=int(d['flag_'+v]or ga['flag_'+v])
            change.append(ch)
    bankref={(r['case'],r['method']):r for r in change if r['mode']=='native'and r['support']=='full'}
    for lab,g in labels(f,'case kind model'):
        assert len(g)==2 and {r['rep']for r in g}=={'0','1'}
        e=bankref[lab['case'],lab['kind']]
        q='A0'if lab['model']=='1'else 'AB0'
        z=dict(**lab,key=e['key'],direct=e[q],bank=exp(lse(floats(g,'both'))-log(2.)),
            signed=exp(lse(floats(g,'signed'))-log(2.)),spread=abs(float(g[0]['both'])-float(g[1]['both'])),
            min_ess=min(floats(g,'both_ess')),peak=max(floats(g,'both_max')),flag=e['flag_'+q])
        z['log_change']=log(z['bank']/z['direct'])
        z['flag']=int(z['flag'] or z['spread']>.15 or abs(z['log_change'])>.1 or z['min_ess']<100 or z['peak']>.1)
        post.append(z)
    counts={key(r,'key mode method rep'):int(r['used'])for r in a if r['support']=='clear'}
    for lab,g in labels(m,'key case mode method bin signal'):
        assert len(g)<=n
        z=dict(**lab,sets=len(g),N=int(sum(floats(g,'used'))))
        w=np.array(floats(g,'used'))
        z['ln']=pool(floats(g,'ln'),w);z['BF']=exp(z['ln'])
        z['prior']=z['N']/sum(counts[key(q,'key mode method rep')]for q in g)
        a0=ref[lab['key'],lab['case'],lab['mode'],'clear',lab['method']]['ln_'+{'A':'A0','B':'B0','both':'AB0'}[lab['signal']]]
        z['fraction']=z['prior']*exp(z['ln']-a0)
        v=probs(np.log(w)+np.array(floats(g,'ln')))
        z['ess']=1./sum(v*v/floats(g,'ess'))
        z['peak']=max(v*floats(g,'peak'))
        z['flag']=int(len(g)<n or z['ess']<500 or z['peak']>.025 or max(v)>.65)
        regions.append(z)
    print('runs',len(c),'check',max(abs(e['delta'])for e in audit),'models',len(summary_rows))
    for r in st:
        if r['mode']=='native' and r['method']=='cal':print(r['key'],r['BF_A0'],r['BF_B0'],r['BF_AB_A'])
    if n!=10:return
    for k,v in [('checks',c),('models',summary_rows),('selected',st),('change',change),
                ('agreement',audit),('posterior',post),('bins',regions)]:summary('sdss_joint_'+k,v)
if __name__=='__main__':run(int(sys.argv[1]) if len(sys.argv)>1 else 10)
