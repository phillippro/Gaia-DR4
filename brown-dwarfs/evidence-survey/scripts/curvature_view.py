"""Joint acceleration comparisons with independent spectral and sky epochs."""
from bright_view import *
def fitall():
    d={}
    for path,case in [('bright',None),('aligned','check'),('alt14','check')]:
        v=[q for q in stack(prefix+path+'/w*.csv')if q['term']=='primary' and (case is None or case==q['rv'])]
        for k,g in group(v,'key frame rv').items():
            if k in d:raise ValueError(k)
            a=combine(g);a.update(folder=path,frame=k[1],key=k[0],rv=k[2])
            a['warning']=int(a['least_ess']<200 or a['peak']>.03 or a['scatter']>.25 or a['qr']>2.e-5 or a['low_grid']>.003)
            d[k]=a
    return d
def benchmark(d):
    v=[]
    for info,g in labels(stack(prefix+'starseq/fit*csv'),'key frame rv loc'):
        k,f,m,h=[info[i]for i in ('key','frame','rv','loc')]
        fit=d[(k,f,m)]
        assert max(floats(g,'qr'))<2.e-5
        lo=min(floats(g,'over_null'));hi=max(floats(g,'over_null'));s=rms(g,'over_null')
        z=avg(g,'over_null')
        expect=fit['log_joint'] if h=='A'else fit['swap']+fit['logrv']
        tail=min(floats(g,'parents'))
        r=dict(**info,runs=len(g),N=sum(floats(g,'N')),sweeps=g[0]['sweeps'],logZ=avg(g,'Z'),sd=s,over_null=z,lo=lo,hi=hi,
               rv_null=g[0]['rv0'],sky_null=g[0]['sky0'],parents_min=tail,qr=max(floats(g,'qr')),
               min_acc=min(floats(g,'min_acc')),original=expect,delta=avg(g,'Z')-expect,
               orig_warning=fit['warning'] if h=='A'else int(fit['min_swap']<200 or fit['peak_swap']>.03),
               path_warning=int(s>.5 or hi-lo>2. or tail<30))
        quant(r,g,'period K e mass incl ja jb pi alpha')
        v.append(r)
    assert sum(a['runs']for a in v)==90
    summary('bright_tempered',v)
def diagnostic(d):
    out=[]
    for head,g in labels(stack(prefix+'gradients/*csv'),'key frame rv'):
        r=d[tuple(head[k]for k in ['key','frame','rv'])]
        q=dict(**head,log_joint=r['log_joint'],A_null=r['A_null'],anchor_warning=r['warning'],nA=r['nA'],nH=r['nH'],
               nB=r['nB'],reps=len(g),N=sum(floats(g,'N')),ess_anchor=min(floats(g,'ess')),qr=max(floats(g,'qr')))
        assert q['qr']<2.e-5
        stats(q,g,'prior rho_au A_bound A_bound150 A_R B_R A_snr B_snr')
        quant(q,g,'A_east A_north B_east B_north A_norm B_norm A_mpsyr B_mpsyr parallax m0 P0')
        for s in ['10','100']:
            tag='slope'+s+'_'
            q[tag+'logz']=avg(g,tag+'Z')
            q[tag+'sd']=rms(g,tag+'Z')
            q[tag+'ess']=min(floats(g,tag+'ess'))
            q[tag+'peak']=max(floats(g,tag+'peak'))
            q[tag+'warning']=int(q['anchor_warning'] or q[tag+'sd']>.12 or q[tag+'ess']<150 or q[tag+'peak']>.05)
            quant(q,g,tag+'rv')
        out.append(q)
    summary('bright_accelerations',out)
    trial=[]
    for k,f0,f1,case in [('w13','nohip','nohip_wideacc','base'),('w13','nohip','nohip_accel','base'),
                 ('w13','nohip_eta940','nohip_wideacc_eta940','base'),('w13','nohip_floor','nohip_wideacc_floor','base'),
                 ('w13','nohip_solo','nohip_wideacc_solo','base'),('w07','orbitacc','wideacc','base'),('w07','orbitacc','accel','base'),
                 ('w14','orbitacc','wideacc','check'),('w14','orbitacc','accel','check'),('w14','nohip','nohip_wideacc','check'),
                 ('w14','nohip','nohip_accel','check'),('w03','nohip','nohip_accel','base')]:
        a=d[(k,f0,case)];b=d[(k,f1,case)]
        assert all(a[i]==b[i]for i in ('nA','nB','nH'))
        ratio=b['log_joint']-a['log_joint']
        gap=b['unperturbed']-a['unperturbed']
        trial.append(dict(key=k,base=f0,expanded=f1,rv=case,nA=a['nA'],nB=a['nB'],nH=a['nH'],s0=a['acc'],s1=b['acc'],
              base_A=a['A_null'],expanded_A=b['A_null'],base_jitter=a['ja50'],expanded_jitter=b['ja50'],
              curvature_with_orbit=ratio,curvature_without_orbit=gap,warning=int(a['warning']or b['warning']),
              log_joint=b['log_joint'],spread=max(a['scatter'],b['scatter']),ess=min(a['least_ess'],b['least_ess']),
              peak=max(a['peak'],b['peak']),mass=b['mass50'],period=b['period50']))
    summary('bright_curvature',trial)
def predict(d,key='w13'):
    src=stack(prefix+'holdsky/'+key+'*.csv')
    rows=[];tot=[]
    for plan in ['spaced','block']:
        ids=read(prefix+'holdsky/groups_'+key+'_'+plan+'.csv')
        for l in ('nohip_accel','nohip_wideacc'):
            a,b=[d[key,k,'base']for k in ('nohip',l)]
            v=[]
            for j in range(5):
                u=[]
                for z in ['nohip',l]:
                    g=[r for r in src if r['term']=='primary'and r['frame']==plan+str(j)+'_'+z]
                    assert len(g)==3
                    u.append(combine(g))
                c,e=u
                held=[r for r in ids if int(r['fold'])==j]
                assert len(held)==a['nA']-c['nA']==b['nA']-e['nA']
                l0=a['log_joint']-c['log_joint'];l1=b['log_joint']-e['log_joint']
                mn=min(e['least_ess'],c['least_ess']);peak=max(e['peak'],c['peak'])
                warn=int(mn<200 or peak>.03 or max(e['scatter'],c['scatter'])>.25)
                v.append(dict(key=key,plan=plan,frame=l,fold=j,n=len(held),width=b['acc'],
                    tied=l0,expanded=l1,improvement=l1-l0,qr=max(c['qr'],e['qr']),ess=mn,peak=peak,warning=warn))
            rows+=v
            tot.append(dict(key=key,plan=plan,frame=l,n=sum(x['n']for x in v),width=b['acc'],wins=sum(x['improvement']>0 for x in v),
                total=sum(x['improvement']for x in v),smallest=min(x['improvement']for x in v),warning=max(x['warning']for x in v)))
    summary('hd76945_predictions',tot);summary('hd76945_folds',rows)
def history(d):
    out=[]
    for info,g in labels(stack(prefix+'oldvis/*.csv'),'key frame rv catalog extra mean_fast'):
        f=d[info['key'],info['frame'],info['rv']]
        q=zrow(g)
        assert max(floats(g,'test'))<2.e-5
        r=dict(**info,**q,anchor_warning=f['warning'],sky17=f['log_joint'],combined=f['log_joint']+q['logz'])
        quant(r,g,'mass period pi ja')
        stats(r,g,'east north sigma_e sigma_n cov residual_2d')
        r['combined_warning']=int(f['warning'] or q['warning'])
        out.append(r)
    assert len(out)==60
    summary('historical_prediction',out)
if __name__=='__main__':
    d=fitall();benchmark(d);diagnostic(d);predict(d);history(d)
