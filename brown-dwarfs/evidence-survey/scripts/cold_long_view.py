"""Absolute long-period localization and older-position checks.

Compute every comparison on like measurements and like nuisance columns.
Numerical ranges refer to separate nested runs. For the four physical
summaries the quantiles come from pooled draws produced on the cluster.
"""
from robust_summary import *
from collections import Counter
from statistics import mean
from itertools import product
CH={'w04':'-ps-tm-wise','w09':'-ps-resolved','w12':'-ps-tm-wise','w21':'-ps-tm'}
main={k:k+'-fine-deltaPi'+s for k,s in CH.items()}
def cat(k):return k+'-fine-deltaPi'+('-all' if k=='w30'else '')
def lmean(y):return lse(y)-log(len(y))
def plain(c):
    return c.replace('-span-diffuse','').replace('-halfIR-halfPS','').replace('-largerPS','').replace('-halfIR','').replace('-noIR','')
def history():
    raw=stack('cold/longs/long_*_?.csv')
    assert max(floats(raw,'check'))<2.e-5
    assert len(set(r['seed']for r in raw))==len(raw)
    data=[r for r in raw if int(r['n'])>=500]
    print('runs',len(raw),'main',len(data),'validation',max(floats(data,'check')))
    estimates={}
    for (c,num),g in sorted(group(data,'case m').items()):
        z=floats(g,'logz')
        assert len(z)>=2 and len(z)==len(set(r['rep']for r in g)),(c,num)
        m=int(num);err=sqrt(sum(v*v for v in floats(g,'err')))/len(g)
        q=dict(key=c[:3],case=c,m=m,runs=len(g),logz=lmean(z),midZ=median(z),minZ=min(z),maxZ=max(z),
              scatter=max(z)-min(z),nominal_se=err,check=max(floats(g,'check')),min_ess=min(floats(g,'ess')),
              peak=max(floats(g,'peak')),min_live=min(floats(g,'n')),calls=sum(floats(g,'calls')))
        for k in g[0]:
            if k.endswith(('05','16','50','84','95','below13','over5000','to2100','below10')):
                q[k]=median(floats(g,k))
                if k in ('AP50','BP50','Aalpha50','Balpha50','Amass50','Bmass50'):
                    q[k+'_lo']=min(floats(g,k));q[k+'_hi']=max(floats(g,k))
        q['flag']=int(q['scatter']>.85 or q['min_ess']<400 or any(q[k+'_hi']>1.3*q[k+'_lo']for k in ('AP50','BP50')if k in q))
        estimates[c,m]=q
    summary('cold_long_runs',estimates.values())
    return estimates
def quadrature():
    curves={}
    for (c,),v in sorted(group(stack('cold/longs/flex_*.csv'),'case').items()):
        a,b=sorted(v,key=lambda r:int(r['n']))
        assert int(b['n'])-int(a['n'])==37
        z=float(b['logz']);err=abs(z-float(a['logz']))
        assert err<.005
        curves[c]=dict(case=c,n=b['n'],logz=z,check=err,lower=int(a['n']),coarser=float(a['logz']),
          sigmaA50=float(b['sigmaA50']),sigmaB50=float(b['sigmaB50']))
    assert len(curves)%7==0
    summary('cold_curvature',curves.values())
    return curves
def oracle(c,g):
    p=plain(c)
    if p not in g and p+'-hostA'in g:p+='-hostA'
    if p not in g:return {}
    d={x[len(p)+1:]:r for x,r in g.items()if x.startswith(p+'-bend')}
    assert len(d)==6,(c,p,len(d))
    best=max(d,key=lambda x:d[x]['logz'])
    return dict(ref=p,base=g[p]['logz'],best=best,curve=d[best]['logz'],acc=d['bend']['logz'],
          jerk=d['bend-jerk']['logz'],curveAvg=lmean([y['logz']for y in d.values()]),int_err=max(y['check']for y in d.values()))
def contrasts(E,C):
    refs={r['key']:r for r in read('results/cold_index.csv')}
    nss={r['key']:r for r in read('cold/input/nss.csv')}
    data=[]
    for c in sorted(set(q[0]for q in E)):
        k=c[:3];b={i:E[c,i]for i in (0,1,2,3)if (c,i)in E}
        r=refs.get(k,{})
        t=dict(key=k,case=c,name=r.get('name','field source'),A=r.get('companion','2E 477'),status=r.get('status','control'),
           primary=int(c==cat(k)and k in refs),follow=int(c==main.get(k,'')),nss=nss.get(k,{}).get('body'),
           nssP=nss.get(k,{}).get('period'),M_A=r.get('M_A'),M_B=r.get('M_B'),flag=max(v['flag']for v in b.values()))
        v=oracle(c,C) if '-bend'not in c else {}
        t.update(v)
        z={j:y['logz'] for j,y in b.items()}
        if 0 in z and v:t['diffZ0']=z[0]-v['base']
        if 0 not in z and v:z[0]=v['base']
        for j,s in enumerate(('zero','A','B','AB')):
            if j not in z:continue
            t['z'+s]=z[j]
            if j in b:t['spread'+s]=b[j]['scatter']
            if j in (1,2):
                u=b[j]
                for suffix in ('P05','P50','P95','P50_lo','P50_hi','e50','alpha05','alpha50','alpha95','mass05','mass50','mass95','massbelow13','Pover5000','f50','K50'):
                    col=s+suffix;t[col]=u[col]
                t['sigma'+s]=u['jit'+s+'50']
                if v and (j==1)==('-hostA'in v['ref']):
                    t.update(assess=s,ln_curve=z[j]-v['curve'],ln_avg=z[j]-v['curveAvg'],ln_acc=z[j]-v['acc'],ln_jerk=z[j]-v['jerk'])
                    for met in ('bend','bend-jerk'):
                        f=v['ref']+'-'+met
                        if (f,j) in E:t['ln_extra_'+met.replace('-','_')]=E[f,j]['logz']-C[f]['logz']
        for label,a,h in [('A0',1,0),('B0',2,0),('BA',2,1),('AB_A',3,1),('AB_B',3,2),('AB0',3,0)]:
            if a in z and h in z:
                t['ln_'+label]=z[a]-z[h]
                if a in b and h in b:
                    t['lo_'+label]=b[a]['minZ']-b[h]['maxZ']
                    t['hi_'+label]=b[a]['maxZ']-b[h]['minZ']
        if len(z)==4:t['ln_mix']=lse([z[2],z[3]])-lse([z[0],z[1]])
        data.append(t)
    standard=[r for r in data if r['primary']]
    assert len(standard)==34
    assert all('ln_mix'in x for x in standard)
    summary('cold_long',standard);summary('cold_long_variants',data)
    print('largest',[(r['key'],round(r['ln_B0'],2),round(r.get('ln_curve',0),2))for r in sorted(standard,key=lambda r:-r['ln_B0'])[:7]])
    print('Gaia checks',len([t for t in standard if 'curve'in t]),'follow',sum(t['follow']for t in data))
    return {t['case']:t for t in data}
def plates(d):
    check=stack('cold/bridge/*check*.csv')
    assert max(floats(check,'err')+floats(check,'conditional'))<2.e-5
    data=stack('cold/bridge/pred*.csv')
    rows=[]
    for (c,pl,num),g in sorted(group(data,'case plate m').items()):
        z=floats(g,'pred')
        assert len(z)>=2 and max(floats(g,'err'))<2.e-5
        t=dict(key=c[:3],case=c,filter=pl,m=num,runs=len(z),n=g[0]['n'],logpred=lmean(z),
          spread=max(z)-min(z),minEss=min(floats(g,'ess')),peak=max(floats(g,'top')),err=max(floats(g,'err')))
        t['flag']=int(t['spread']>.4 or t['minEss']<100 or t['peak']>.05)
        rows.append(t)
    summary('cold_PS_predict',rows)
    summary('cold_plate_checks',check)
    for s in ('validation','wise','infrared','miri_plate'):summary('cold_field_'+s,read('cold/field/'+s+'.csv'))
    # Each row of these tables has the normalized prior for stellar motion
    # held constant for both the orbit and the comparison polynomial(s).
    dyn=stack('cold/physical/wide_*.csv')+stack('cold/physical/all09_*.csv')
    keep={};rows=[]
    for (law,c,m),g in group(dyn,'law case m').items():
        if len(g)>1:assert len(set(x['lnZ']for x in g))==1
        keep[law,c,int(m)]=g[0]
    for (law,c,m),v in sorted(keep.items()):
        if m!=2 or not v.get('lnZ'):continue
        k=c[:3];t=dict(key=k,case=c,law=law,main=int(main.get(k)==c),logz=float(v['lnZ']),n=v['nrep'],spread=v['rangeZ'],
          bound=v['bound'],extra=v['boundExtra'],ess=float(v['ess']),warning=int(float(v['ess'])<100))
        ref=plain(c)
        if (law,ref,0)in keep:
            f=keep[law,ref,0]
            if f.get('lnZ'):t.update(ln_B0=t['logz']-float(f['lnZ']),ess0=f['ess'])
            q=[w for (l,p,g),w in keep.items()if l==law and g==0 and p.startswith(ref+'-bend')and w.get('lnZ')]
            if q:
                w=max(q,key=lambda r:float(r['lnZ']))
                t.update(curve=w['case'][len(ref)+1:],ln_curve=t['logz']-float(w['lnZ']),essC=w['ess'],nC=len(q))
                t['warning']=int(t['warning']or len(q)!=6 or min(float(w['ess']),float(f.get('ess')or '0'))<100)
        for lab in ('BP','Be','Balpha','Bmass','BK','func','vel','escape','critical'):
            for p in ('05','50','95'):t[lab+p]=v[lab+p]
        t['below13']=v['Bmassbelow13']
        if law=='flat'and c in d:assert abs(t['logz']-d[c]['zB'])<1.e-5
        rows.append(t)
    summary('cold_physical_tests',rows)
    sources=stack('cold/physical/summary_*_?.csv')
    assert len(sources)==32
    summary('cold_mass_function',sources)
    summary('cold_dilution',stack('cold/physical/dilute_*.csv'))
    summary('cold_predictions',stack('cold/physical/predict_*.csv'))
    table=[]
    for i in range(4):
        a=read(f'cold/physical/check_image_{i}.csv')
        for row in a:row['dataset']=i
        table+=a
    summary('cold_miri_predictions',table)
    outputs=[]
    for attrs,ls in sorted(group(table,'dataset date atlas model added law').items()):
        g=[r for r in ls if r['m']=='2' and '-span'not in r['case']]
        if not g:continue
        assert len(g)==1
        y=g[0]
        c=y['case'];z=float(y['logpred'])
        t={j:y[j]for j in 'dataset date atlas model added law case neff distance dx dy pred_x pred_y std_x std_y tail'.split()}
        t['valid']=int(y['date']=='0');t['logpred']=z
        for s in ('','-bend','-bend-low','-bend-jerk','-span-diffuse'):
            for a in ls:
                if a['case']==c+s and a['m']==('2'if 'span'in s else '0'):
                    t['ln_'+(s[1:].replace('-','_')if s else 'zero')]=z-float(a['logpred'])
        outputs.append(t)
    summary('cold_miri',outputs)
    primary=[]
    for k,c in main.items():
        z=d[c]
        x=next(r for r in sources if r['case']==c and r['law']=='flat')
        row={p:z.get(p)for p in ('key','case','name','A','nss','nssP','flag','M_A','M_B','ln_B0','ln_A0','ln_BA','ln_AB_A','ln_AB_B','ln_curve','ln_avg','ln_acc','ln_jerk','curve','best','spreadB','zB','base')}
        row.update({p:x[p]for p in ('nrep','bound','boundExtra','Pshort','Plong','frac_below_10','Bmassbelow13')})
        for lab in ('pi','BP','Be','Balpha','BK','Bmass','func','critical','vel','escape','proj','Bm30','Bm50','Bm80','Binc'):
            for p in ('05','16','50','84','95'):row[lab+p]=x[lab+p]
        for p in ('05','50','95'):row['minTotal'+p]=8.*float(x['func'+p])
        for s in ('disk','gauss','narrow'):
            q=next(r for r in rows if r['case']==c and r['law']==s)
            row['ln_curve_'+s]=q.get('ln_curve')
            row['warning_'+s]=q['warning']
        primary.append(row)
    summary('cold_follow',primary)
if __name__=='__main__':plates(contrasts(history(),quadrature()))
