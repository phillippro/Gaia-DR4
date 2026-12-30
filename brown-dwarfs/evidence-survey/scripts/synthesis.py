"""Compact tables, generated entirely from the small retained results.
No sampler, shared library or network needed. Log values are natural logs.
"""
from pathlib import Path
import csv,math,statistics as st
from collections import Counter,defaultdict
D=Path(__file__).resolve().parents[1]
T=D/'tables'
S=D/'results'
S.mkdir(exist_ok=True)
IDS=['206893','190406','4747','72946','984','182488']
labels=dict(zip(IDS,['HD 206893','HR 7672','HD 4747','HD 72946','HD 984','Gl 758']))
EDGES=[(0,1),(0,2),(1,3),(2,3),(1,4)]
def read(fn,folder=T):
    with open(folder/(fn+'.csv'),encoding='utf-8-sig') as stream:return list(csv.DictReader(stream))
def gather(glob,folder=T):
    return sum([read(p.stem,folder) for p in sorted(folder.glob(glob+'.csv'))],[])
def save(name,rows,folder=S):
    assert rows,name
    with open(folder/(name+'.csv'),'w') as f:
        cols=list(dict.fromkeys(k for r in rows for k in r))
        w=csv.DictWriter(f,cols);w.writeheader();w.writerows(rows)
def sel(rows,**kwargs):
    return [r for r in rows if all(str(r[key])==str(v) for key,v in kwargs.items())]
def one(rows,**kwargs):
    q=sel(rows,**kwargs)
    assert len(q)==1,(len(q),kwargs)
    return q[0]
def sums(x):
    m=max(x)
    return m+math.log(sum(math.exp(v-m) for v in x))
def mix(z,p):return sums([v+math.log(w) for v,w in zip(z,p) if w>0.])
def lohi(vals):
    return min(vals),st.median(vals),max(vals)
def numbers(rows,key):return [float(r[key]) for r in rows]
def models(rows,key='logz'):
    return {int(r['model']):float(r[key]) for r in rows}
def log_odds(z,p=.5):
    return mix([z[2],z[3]],[1.-p,p])-mix([z[0],z[1]],[1.-p,p])
def diag(z):
    return dict(lnA0=z[1]-z[0],lnB0=z[2]-z[0],lnAB0=z[3]-z[0],lnBA=z[2]-z[1],lnAB_A=z[3]-z[1],
         lnMix=log_odds(z),**(dict(lnAA0=z[4]-z[0],lnAB_AA=z[3]-z[4]) if 4 in z else {}))
def odds_rows(k,name,z):
    for p in [0.,.1,.25,.5,.75,.9,1.]:
        v=log_odds(z,p);a=math.exp(v)
        yield dict(hd=k,run=name,prob_A=p,lnB=v,BF=a,
                   post_B_if_prior_1pct=a/(a+99),post_B_if_prior_10pct=a/(a+9),post_B_if_prior_equal=a/(a+1))
def hypotheses():
    logs=read('final_logz');reps=read('final_runs');smc=read('smc_logz')
    p0=read('final_priors');switch=gather('switch_*');bar=gather('ratio_*')
    links=gather('links_*');clones=gather('clone_*')
    inventory=read('inventory',D/'inputs')
    assert (len(logs),len(reps),len(switch),len(bar))==(30,90,60,120)
    assert len(links)==114
    summary=[];edges=[];ledger=[];paths=[];contrib=[];odds=[];alt=[];err=[];cl=[]
    for k in IDS:
        info=dict(hd=k,name=labels[k])
        inv=one(inventory,HD=k)
        base=sel(logs,hd=k)
        z=models(base);zsmc=models(sel(smc,hd=k))
        for r in base:
            fit=sel(reps,hd=k,model=r['model'])
            L=numbers(fit,'logz');assert len(L)==3
            assert abs(sums(L)-math.log(3.)-float(r['logz']))<1.e-8
        odds+=list(odds_rows(k,'nested',z))
        component={}
        for method in ['main','slice','third','bridge','switch_fwd','switch_rev']:
            component[method]={}
            for a,b in EDGES:
                if method.startswith('switch'):
                    row=one(switch,hd=k,lo=a,hi=b,rev=int(method=='switch_rev'))
                else:row=one(bar,hd=k,lo=a,hi=b,folder=method)
                component[method][a,b]=float(row['ln_ratio'])
            y=component[method];loop=y[0,1]+y[1,3]-y[0,2]-y[2,3]
            err.append(dict(info,method=method,ln_loop=loop,**{'ln%d%d'%(b,a):y[a,b] for a,b in EDGES}))
        for a,b in EDGES:
            obs=[component[q][a,b] for q in ['main','slice','third','bridge']]
            br=sel(bar,hd=k,lo=a,hi=b);ol=min(numbers(br,'overlap'))
            fw=component['switch_fwd'][a,b];rv=component['switch_rev'][a,b]
            ns=[]
            for group in ['main','slice','third']:
                vz=models(sel(reps,hd=k,folder=group))
                ns.append(vz[b]-vz[a])
            e=dict(info,den=a,num=b,nested=z[b]-z[a],main=ns[0],slice=ns[1],third=ns[2],smc=zsmc[b]-zsmc[a],
                BAR_min=min(obs),BAR_med=st.median(obs),BAR_max=max(obs),min_overlap=ol,forward=fw,reverse=rv,path_diff=abs(fw-rv))
            edges.append(e)
        r=one(edges,hd=k,den=0,num=2)
        for name in ['base','inner_beta13','uniform_mass','apocentre_window','B_ratio_0p10','outer_uniform_e']:
            rows=sel(p0,hd=k,prior=name);c=models(rows)
            alt.append(dict(info,prior=name,min_ESS=min(numbers(rows,'ess')),**diag(c)))
        for rep in range(6):
            L=sel(links,hd=k,rep=rep)
            assert len(L)==3+int(k=='206893')
            assert int(L[-1]['end'])==(15 if k=='206893' else 7)
            ll=-float(L[-1]['lnZrel'])
            assert abs(ll+sum(numbers(L,'increment')))<1.e-7
            row=dict(info,rep=rep,order='-'.join(q['channel'] for q in L),endpoint=ll,factor=math.exp(ll),source=L[0]['folder'])
            for c,t in [(1,'Gaia'),(2,'Hip'),(4,'RV'),(8,'cA')]:
                if c==8 and k!='206893':continue
                row[t]=-float(one(L,channel=c)['increment'])
            paths.append(row)
        pathrows=[a for a in paths if a['hd']==k];vals=numbers(pathrows,'endpoint')
        d=dict(info,lnBA_mean=st.mean(vals),lnBA_min=min(vals),lnBA_max=max(vals),BA_geomean=math.exp(st.mean(vals)),
                BA_min=math.exp(min(vals)),BA_max=math.exp(max(vals)))
        for bit,key in [(1,'Gaia'),(2,'Hip'),(4,'RV'),(8,'cA')]:
            if bit==8 and k!='206893':continue
            ds=numbers(pathrows,key);first=numbers([v for v in pathrows if v['order'].startswith(str(bit)+'-')],key)
            d.update({key+'_average':st.mean(ds),key+'_min':min(ds),key+'_max':max(ds),key+'_first':st.mean(first) if first else ''})
        contrib.append(d)
        for c in sel(clones,hd=k,model=2,cut='all'):
            cl.append(dict(info,branch=c['branch'],**{q:c[q] for q in ['n','period50','moon_Mj50','star_Mj50','alpha_uas50','K_m_s50','image_cost50','scan_cost50','rv_cost50','total_cost50','cheaper']}))
        summary.append(dict(info,images_B=inv['images_B'],images_c=inv['images_c'],Gaia=inv['Gaia'],Hip=inv['Hip'],
                stellar_RV=int(inv['RV_ground'])+int(inv['RV_Gaia']),**diag(z),BF_B0=math.exp(z[2]-z[0]),
                BF_mix=math.exp(log_odds(z)),switch_B0_low=min(r['forward'],r['reverse']),switch_B0_high=max(r['forward'],r['reverse']),
                BAR_B0=r['BAR_med'],BAR_B0_min=r['BAR_min'],BAR_B0_max=r['BAR_max'],
                matched_BA=d['BA_geomean'],matched_BA_min=d['BA_min'],matched_BA_max=d['BA_max']))
    for name,rows in [('systems',summary),('models',edges),('paths',paths),('channels',contrib),('copied_wobble',cl),
                    ('closure',err),('prior_changes',alt),('occurrence_assumptions',odds)]:
        save(name,rows)
    return summary


def uncertainty():
    # Preserve model odds, overlap tests and fitted calibration parameters.
    # Compare distinct noise models only when likelihoods use identical responses.
    alt=gather('altbar_*')
    bars=[]
    for k,s,a,b in sorted(set((r['hd'],r['noise'],r['lo'],r['hi']) for r in alt)):
        q=sel(alt,hd=k,noise=s,lo=a,hi=b)
        bar=lohi(numbers(q,'ln_ratio'));ns=numbers(q,'nested')
        bars.append(dict(hd=k,noise=s,den=a,num=b,n=len(q),bar_low=bar[0],bar_med=bar[1],bar_high=bar[2],
                     overlap_min=min(numbers(q,'overlap')),nested_low=min(ns),nested_high=max(ns),
                     max_diff=max(abs(x-y) for x,y in zip(numbers(q,'ln_ratio'),ns))))
    save('checks_alternatives',bars)
    v=gather('transferred_*');paths=[];trans=[]
    for folder,label in [('robust02','unknown_visit'),('scale02','seasonal'),('scale05','seasonal_277'),('scale06','seasonal_470_540')]:
        q=sel(v,folder=folder);assert len(q)==24
        for j in range(6):
            qs=sel(q,rep=j)
            assert len(qs)==4 and int(qs[-1]['end'])==15
            row=dict(hd=206893,method=label,rep=j,order='-'.join(r['channel'] for r in qs),
                lnBA=-float(qs[-1]['lnZrel']),initial_ESS=qs[0]['Bprior_ess'],min_ancestors=min(numbers(qs,'ancestors')))
            for num,c in [(1,'Gaia'),(2,'Hip'),(4,'RV'),(8,'cA')]:row[c]=-float(one(qs,channel=num)['increment'])
            assert abs(sum(row[c] for c in ['Gaia','Hip','RV','cA'])-row['lnBA'])<1.e-7
            paths.append(row)
        p=sel(paths,method=label);vals=numbers(p,'lnBA');m=st.mean(vals)
        r=dict(hd=206893,run=label,lnBA=m,BA=math.exp(m),BA_min=math.exp(min(vals)),BA_max=math.exp(max(vals)))
        for num,key in [(1,'Gaia'),(2,'Hip'),(4,'RV'),(8,'cA')]:
            r[key+'_avg']=st.mean(numbers(p,key))
            r[key+'_first']=st.mean(numbers([a for a in p if a['order'].startswith(str(num)+'-')],key))
        trans.append(r)
    save('transfer_paths',paths);save('transfer',trans)
    flex=read('hierarchy');direct=gather('orbit_noise_*');assert len(direct)==48
    save('direct_hierarchy',direct)
    visit=read('robust_evidence');era=read('era');base=read('final_logz')
    out=[];prior=[];tests=[];mixes=[]
    for k in ['206893','4747','190406','72946']:
        rows=sel(base,hd=k)
        z=models(rows)
        def add(label,rs,key='logz',method='kepler',p_one='',key500='p470_540',bar='',same=True):
            zz=models(rs,key)
            assert len(zz)==len(rs)
            if len(zz)<3:return
            r=one(rs,model=2);r0=one(rs,model=0)
            h=dict(hd=k,noise=label,method=method,prob_one=p_one,logz0=zz[0],delta_null=zz[0]-z[0] if same else '',
                min_ESS=min(numbers(rs,'ess')),max_spread=max(numbers(rs,'spread')),lnA0=zz[1]-zz[0],lnB0=zz[2]-zz[0],
                BF_B0=math.exp(zz[2]-zz[0]),lnBA=zz[2]-zz[1],
                p500=r.get(key500,''),near277=r.get('near277',''))
            if 3 in zz:
                h.update(diag(zz));h['BF_mix']=math.exp(h['lnMix'])
                if k=='206893':prior.extend(odds_rows(k,method+'_'+label+'_'+str(p_one),zz))
            if k=='206893':
                h['p60127_0']=r0.get('p_2023',r0.get('p_60127',''));h['p60127_B']=r.get('p_2023',r.get('p_60127',''))
            if bar:
                c=one(bars,hd=k,noise=bar,den=0,num=2)
                h.update({j:c[j] for j in ['bar_low','bar_med','bar_high','overlap_min']})
            if r0.get('year50'):
                h.update({s:r0[s] for s in ['year16','year50','year84','G50']})
            out.append(h)
            return zz
        add('reference',rows)
        for label in ['year','floor23','order6year','softall']:
            add(label,sel(era,hd=k,label=label),same=label!='order6year')
        add('unknown_visit',sel(visit,hd=k,preset='base'),p_one=.5,bar='outlier')
        for method,a in [('kepler',flex),('ias15',direct)]:
            for tag in ['usual','order6']:
                for p in ['0.0','0.1','0.5','1.0']:
                    q=sel(a,hd=k,tag=tag,preset='base',prob_one=p)
                    if not q:continue
                    label='seasonal' if tag=='usual' else 'seasonal_order6'
                    bar=('season' if tag=='usual' else 'order6') if p=='0.5' and method=='kepler' else ''
                    cz=add(label,q,method=method,p_one=p,key500='peak',bar=bar,same=tag=='usual')
                    if tag=='usual' and k=='206893' and p=='0.5':
                        if method=='kepler':
                            for mass in [.001,.01,.1,.5,.9]:
                                M={j:mix([z[j],cz[j]],[1.-mass,mass]) for j in cz}
                                mixes.append(dict(hd=k,p_seasonal=mass,posterior_if_null=mass*math.exp(cz[0]-M[0]),
                                        **diag(M),BF_B0=math.exp(M[2]-M[0]),BF_mix=math.exp(log_odds(M))))
                        for r in sel(a,hd=k,tag=tag,prob_one=p):
                            j=int(r['model'])
                            if j not in (2,3):continue
                            den=j-2
                            tests.append(dict(hd=k,method=method,period=r['preset'],model=j,den=den,gain=float(r['logz'])-cz[den],
                                BF=math.exp(float(r['logz'])-cz[den]),ess=r['ess'],p_2023=r['p_2023'],p500=r['peak'],near277=r['near277']))
    save('calibration',out);save('period_conditions',tests);save('noise_prior',mixes);save('odds_under_calibration',prior)
def checks4747():
    # Deliberately choose only identical observed points and common error models.
    era=read('era');physical=read('physical')
    b=[models(sel(read('case_'+s+'_logz'),hd='4747')) for s in ['coldG','inflate59802','inflate60146']]
    b.append(models(sel(era,hd='4747',label='bothwide')))
    q=[]
    for j,ids in enumerate([[3,4],[8,9],[10,11]]):
        q.append({0:b[j][0],**{n+1:float(one(physical,folder='hill%02d'%m)['logZ']) for n,m in enumerate(ids)}})
    q.append({0:b[3][0],**models(sel(era,label='bothbound'))})
    rows=[]
    for name,seq in [('unbounded',b),('bounded',q)]:
        for p in [.01,.05,.1,.25,.5]:
            prob=[(1.-p)**2,p*(1.-p),p*(1.-p),p**2]
            z=[mix([x[j] for x in seq],prob) for j in range(3)]
            row=dict(hd=4747,apocentre=name,prior_inflate_each=p,lnZ0=z[0],lnZB=z[2],lnB0=z[2]-z[0],
                     BF_B0=math.exp(z[2]-z[0]),lnA0_original_diagnostic=z[1]-z[0],unresolved_A=(name=='bounded'))
            for a,key in enumerate(['none','59802','60146','both']):
                for j,c in [(0,'null'),(2,'B')]:row[c+'_'+key]=prob[a]*math.exp(seq[a][j]-z[j])
            for c in ['null','B']:assert abs(sum(v for k,v in row.items() if k.startswith(c+'_'))-1.)<1.e-9
            rows.append(row)
    save('two_visit_mixture',rows)
def mechanics():
    rows=[]
    for name,g,p in [('short','stability_*','case'),('extended','extended_*','mode'),('more','dynamics_more_*','mode')]:
        data=gather(g)
        for k,j,label in sorted(set((r['hd'],r['model'],r[p]) for r in data)):
            q=sel(data,hd=k,model=j,**{p:label});r=sel(q,status='retained')
            events=Counter(v['status'] for v in q)
            repeats=[v for v in q if v['refined']]
            rows.append(dict(hd=k,model=j,run=name,branch=label,cycles=q[0].get('cycles',3),n=len(q),
                retain=len(r),retain_fraction=len(r)/len(q),passed_full=len(sel(r,partial_span='False')),
                capped=len(sel(q,partial_span='True')),capped_pass=len(sel(r,partial_span='True')),
                plan_median_years=st.median(numbers(q,'planned_yr')),
                plan_low_years=min(numbers(q,'planned_yr')),plan_high_years=max(numbers(q,'planned_yr')),
                retained_energy_max=max(numbers(r,'de'),default=''),refined=len(repeats),
                retained_agreement=sum((a['status']=='retained')==(a['refined']=='retained') for a in repeats),
                **{t:events[t] for t in ['pericentre','large_change','unbound','close','escape']}))
    save('stability',rows);save('direct_dynamics',gather('nbody_*'))
    q=read('held_predictions')
    assert len(q)==35
    save('holdout',[dict(hd=r['hd'],mjd=r['time'],model=r['model'],east_residual=r['d_e'],north_residual=r['d_n'],
        separation=r['dist'],mahalanobis=r['mahal'],fraction_larger=r['exceed'],n=r['n'],ESS=r['ess'],
        score_change=r['score_M0'],pred_density_ESS=r['pred_ess'],density_warning=float(r['pred_ess'])<50.,
        training_p500=r['pre500'],training_p277=r['pre277']) for r in sorted(q,key=lambda x:(x['time'],x['model']))])
def velocity_checks():
    s=gather('sappey_*');v=[]
    for scope in sorted(set((a['scheme'],a['test'],a['dt']) for a in s)):
        scheme,test,dt=scope
        q=sel(s,scheme=scheme,test=test,dt=dt,kind='base')
        if not q:continue
        for hi in [2,3]:
            if not sel(q,model=hi):continue
            lo=hi-2;r=one(q,model=hi);a=one(q,model=lo)
            pre=float(r['z'])-float(a['z']);post=float(r['updated'])-float(a['updated'])
            v.append(dict(hd=206893,test=test,scheme=scheme,dt=dt,model=hi,den=lo,pre=pre,post=post,change=post-pre,
                  multiplier=math.exp(post-pre),ess=min(numbers([r,a],'ess')),obs=r['observed'],sigma=r['sigma_diff'],
                  expected0=a['diff50'],expectedB=r['diff50']))
    save('resolved_velocity',v)
    s=read('direct_B');v=[]
    for k,u in sorted(set((a['hd'],a['sigma_zero']) for a in s)):
        q=sel(s,hd=k,sigma_zero=u)
        for hi in [2,3]:
            lo=hi-2;r=one(q,model=hi);a=one(q,model=lo)
            pre=float(r['pre'])-float(a['pre']);post=float(r['post'])-float(a['post'])
            v.append(dict(hd=k,sigma_zero=u,model=hi,den=lo,pre=pre,post=post,change=post-pre,multiplier=math.exp(post-pre),
                ess=min(numbers([r,a],'ess')),obs=r['v_obs'],obs_err=r['err'],predicted_no_moon=a['v_pre50'],predicted_moon=r['v_pre50']))
    save('other_velocities',v)
def main():
    hypotheses()
    uncertainty()
    checks4747()
    mechanics()
    velocity_checks()
if __name__=='__main__':main()
