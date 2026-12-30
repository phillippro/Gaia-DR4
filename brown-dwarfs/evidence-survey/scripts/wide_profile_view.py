"""Mass and period constraints at fixed B subsystem masses. Report the
Gaussian integrals, independent restricted fits and broad comparisons
separately. A cell's evidence uses its own normalized prior.
"""
from robust_summary import *
from statistics import mean
def unique(data,cols):
    rows=group(data,cols)
    assert all(len(x)==1 for x in rows.values())
    return {k:v[0] for k,v in rows.items()}
def audit():
    out=[]
    for p,n in [('profile_test','err_dense'),('direct_test','error')]:
        for run in ['mac','pi']:
            g=read('extended/%s_%s.csv'%(p,run));assert max(floats(g,n))<3.e-6
            out.append(dict(test=p,machine=run,n=sum(map(int,floats(g,'n'))),error=max(floats(g,n))))
    save('wide_profile_test',out)
anchored=False
drop_mode=False
custom=None
def save(tag,rows):
    if custom:
        summary(tag.replace('wide_profile',custom+'_profile'),rows);return
    if drop_mode:
        summary(tag.replace('wide_profile','drop_profile'),rows);return
    summary(tag.replace('wide_profile','anchor_profile') if anchored else tag,rows)
def family(p):
    if custom:return stack('extended/'+custom+'/profiles/'+p+'_*.csv')
    if drop_mode:return stack('extended/dropfits/profiles/'+p+'_*.csv')
    if anchored:return stack('extended/aprofiles/'+p+'_*.csv')
    return sum([stack('extended/profiles/'+p+'_'+k+'_*.csv') for k in ['main','nom','ang','sens']],[])
def profiles():
    q=family('check')
    checks=[]
    for (case,),t in group(q,'case').items():
        row=dict(case=case,samples=sum(set_count(t)))
        for k in ['err_prior','err_response','err_sum','err_quad']:
            row[k]=max(floats(t,k))
        assert max(row[k] for k in row if k.startswith('err'))<3.e-6
        checks.append(row)
    if not (anchored or drop_mode or custom):assert len(checks)==34
    save('wide_profile_check',checks)
    out=[];refs=[];baseline={};details=[]
    edge=unique(read('results/anchor_edges.csv') if anchored else read('results/paired_edges.csv')+read('results/extended_edges.csv'),'case test')
    if custom:edge=unique(read('results/'+custom+'_edges.csv'),'case test')
    if drop_mode:edge=unique(read('results/drop_edges.csv'),'case test')
    key='case mass region p0 p1 edge'
    for groupkey,g in sorted(group(family('cells'),key).items()):
        c,m,label,p0,p1,which=groupkey
        assert len(g)==2 and len(set(q['rep'] for q in g))==2
        x=dict(key=c.split('-')[0],**dict(zip(key.split(),groupkey)),runs=len(g))
        ref=g[0]
        for k in 'nominal q0 q1 m0 m1 prior N'.split():x[k]=ref[k]
        u=floats(g,'logBF')
        x['ln']=lse(u)-log(len(u));x['BF']=exp(x['ln'])
        x['min_BF']=exp(min(u));x['max_BF']=exp(max(u));x['spread']=max(u)-min(u)
        for k in ['ess','parent_ess']:x[k]=min(floats(g,k))
        for k in ['parent_max','weight_max','halves']:x[k]=max(floats(g,k))
        x['caution']=int(min(x['ess'],x['parent_ess'])<100 or x['parent_max']>.05 or x['halves']>.35 or x['spread']>.32)
        if label=='full' and float(p0)==10.:
            baseline[c,m,which]=x['ln']
            if x['nominal']=='1' and (not (drop_mode or custom) or (c,which) in edge):
                d=edge[c,which]
                refs.append(dict(case=c,edge=which,base=d['BF'],method=d['method'],profile=x['BF'],gap=x['ln']-float(d['ln_selected']),
                    sigma_flag=x['caution'],prior_flag=d['caution'],parent_ess=x['parent_ess']))
        out.append(x)
    for x in out:
        y=baseline[x['case'],x['mass'],x['edge']]
        x['posterior_fraction']=float(x['prior'])*exp(x['ln']-y)
        if x['region'] not in ['full','large','tail','one','two','threefive','fourfive']:details.append(x)
    for k,t in group(details,'case mass edge').items():
        assert len(t)==15
        assert abs(sum(floats(t,'posterior_fraction'))-1.)<1.e-9
    save('wide_profile_edges',refs);save('wide_profile_cells',out)
    print('broad check',len(refs),max(map(abs,floats(refs,'gap'))))
    return out
def set_count(t):
    d=unique([b for b in t if b['mass']==t[0]['mass']],'rep j')
    assert len(d)==4 or (drop_mode and len(d)==2)
    return [int(x['N']) for x in d.values()]
def restricted(P):
    root='extended/arestricted/' if anchored else 'extended/restricted/'
    if drop_mode:root='extended/dropfits/direct/'
    if custom=='contrast':root='extended/cdirect/'
    ds=stack(root+'path_*.csv');fits=stack(root+'fit_*.csv')
    fit=unique(fits,'case j rep');out=[]
    assert len(ds)==len(fit)
    for (c,tag,edge),rows in sorted(group(ds,'case region edge').items()):
        assert len(set(r['rep'] for r in rows))==len(rows)>=2
        f=[fit[c+'_'+tag,('2' if edge=='B0' else '3'),r['rep']] for r in rows]
        r=rows[0];label=tag.split('M')[0]
        m=str(round(float(r['mass']),7))
        original=P[c,m,label,r['p0'],r['p1'],edge]
        assert max(abs(float(r[k])-float(original[k])) for k in ['q0','q1'])<1.e-9
        a=dict(case=c,region=label,mass=m,edge=edge,reps=len(rows),p0=r['p0'],p1=r['p1'],q0=r['q0'],q1=r['q1'])
        join(a,rows,'lnBF forward nested')
        join(a,rows,'eff_parent eff_rev ess_posterior overlap forward_eff',[min],['min'])
        join(a,rows,'high_parent high_rev high_fwd half forward_half forward_max',[max],['max'])
        join(a,f,'PB05 PB50 PB95 mB50 mB95',[median],['mid'])
        a['ln']=a['lnBF_mid'];a['BF']=exp(a['ln']);a['min_BF']=exp(a['lnBF_lo']);a['max_BF']=exp(a['lnBF_hi'])
        a['spread']=a['lnBF_hi']-a['lnBF_lo']
        a['profile']=original['BF'];a['delta']=a['ln']-original['ln'];a['profile_flag']=original['caution']
        a['nested_delta']=a['ln']-a['nested_mid']
        a['caution']=int(a['eff_parent_min']<100 or a['eff_rev_min']<100 or a['ess_posterior_min']<400 or
            a['spread']>.32 or a['high_parent_max']>.05 or a['high_rev_max']>.05 or a['half_max']>.35 or a['overlap_min']<.05 or
            abs(a['nested_delta'])>.6 or (not a['profile_flag'] and abs(a['delta'])>.35))
        out.append(a)
    save('wide_profile_refits',out)
    # Retain older independently sampled G 210-26 conditional fits as
    # out-of-sample validations of the new integration.
    for v in read('results/g210_regions.csv'):
        if v['case'] not in ['g210','g210-angle-deltaPi-free-heavy']:continue
        region=v['region']
        if region=='halftwo':region='two'
        i=(v['case'],'50.0' if v['case']=='g210' else '75.0',region,v['p0'],v['p1'],v['label'])
        if i not in P:continue
        q=P[i]
        assert abs(float(v['q0'])-float(q['q0']))<1.e-9 and abs(float(v['q1'])-float(q['q1']))<1.e-9
        out.append(dict(case=i[0],mass=i[1],region=region,p0=i[3],p1=i[4],edge=i[5],reps=v['n'],
             BF=float(v['BF']),ln=float(v['lnBF_mid']),min_BF=float(v['BFlo']),max_BF=float(v['BFhi']),
             profile=q['BF'],delta=float(v['lnBF_mid'])-q['ln'],profile_flag=q['caution'],caution=1-int(v['reliable'])))
    save('wide_profile_independent',out)
    return unique(out,'case mass region p0 p1 edge')
def main():
    global anchored
    anchored='--anchor' in sys.argv[1:]
    if not anchored:audit()
    else:
        rows=[]
        for mode in ['mac','pi']:
            trials=read('extended/aregion_'+mode+'.csv')
            err=max(floats(trials,'err_dense')+floats(trials,'error'))
            assert err<3.e-6
            rows.append(dict(mode=mode,n=sum(map(int,floats(trials,'n'))),error=err))
        save('wide_profile_test',rows)
    u=profiles();key='case mass region p0 p1'
    P=unique(u,key+' edge');direct=restricted(P)
    odds=unique(read('results/anchor_odds.csv') if anchored else read('results/paired_odds.csv')+read('results/extended_odds.csv'),'case')
    rows=[]
    for k,p in sorted(group(u,key).items()):
        assert len(p)==2
        c,m,r,a,b=k
        out=dict(key=c.split('-')[0],**dict(zip(key.split(),k)))
        for name in ['nominal','prior','q0','q1','m0','m1']:out[name]=p[0][name]
        for e in ['B0','AB_A']:
            ident=k+(e,)
            alias=(c,m,'last',a,b,e) if r=='fourfive' and float(m)==50. else ident
            chosen=ident if ident in direct or alias not in direct else alias
            if chosen!=ident:
                for term in ('p0','p1','q0','q1'):
                    assert float(P[ident][term])==float(P[chosen][term])
            q=direct.get(chosen,P[ident])
            out[e]=q['BF'];out[e+'_method']='direct' if chosen in direct else 'integral'
            out[e+'_lo']=q['min_BF'];out[e+'_hi']=q['max_BF'];out[e+'_caution']=q['caution']
        factor=float(odds[c,]['ln_A0'])
        out['mix']=exp(lse([log(out['B0']),log(out['AB_A'])+factor])-lse([0.,factor]))
        out['flag']=max(out['B0_caution'],out['AB_A_caution'],int(odds[c,]['flag_A0']=='1' and abs(log(out['B0']/out['AB_A']))>.3))
        rows.append(out)
    save('wide_profile_odds',rows)
    s=[t for t in rows if t['nominal']=='1' and float(t['p0'])==100. and t['region'] in ('two','fourfive','last')]
    save('wide_profile_long',s)
    for t in s:
        if t['region']=='fourfive':print(t['case'],*(round(t[q],3) for q in ['B0','AB_A','mix','flag']))
if __name__=='__main__':main()
