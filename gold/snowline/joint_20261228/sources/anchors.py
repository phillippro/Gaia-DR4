"""Identify orbital modes only. No catalogue amplitude is treated as an independent new measurement."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'code'))
from shared import *
from reduce_scans import sha

def run(prev,temp,out):
    proxy=by([r for r in read(prev/'results/rv_proxy.csv') if r['regime']=='cold'],'candidate')
    dif=by(read(prev/'results/rv_differences.csv'),'planet')
    supplements=by(read(prev/'results/derived_axes.csv'),'planet')
    base=by(read(prev/'input/ps_by_id.csv'),'pl_name')
    compare=by(read(prev/'results/followup.csv'),'candidate')
    paper=by(read(out/'rv_stars.csv'),'host')
    rows=read(temp/'orbit_ps.csv')
    ps=groups(rows,'pl_name')
    focus=set(dif)|set(supplements)
    active={base[n]['host'] for n in focus}
    assert len(proxy)==136 and len(dif)==149 and len(focus)==152
    anchors=[]
    used=set()
    for n,v in base.items():
        h=v['host']
        if h not in active:continue
        role='plot' if n in proxy else 'archive' if n in dif else 'axis' if n in supplements else 'nuisance'
        target=role!='nuisance'
        m=float(paper[h]['msun'])
        a=proxy.get(n,{})
        p=number(a.get('ps_period'),number(v['pl_orbper']))
        mp=number(a.get('ps_mj'),number(v['pl_bmassj']))
        eb=number(v['pl_orbeccen'],.08)
        if not np.isfinite(p) and number(v['pl_orbsmax'])>0:
            guess=period(float(v['pl_orbsmax']),m,number(v['pl_bmassj'],0.))
            choices=[number(r['pl_orbper']) for r in ps[n] if number(r['pl_orbper'])>0]
            p=min(choices,key=lambda x:abs(np.log(x/guess))) if choices else guess
        if not np.isfinite(p):
            if target:raise RuntimeError(n)
            continue
        # Prefer exactly the published solution matching the plotted period, then a similar orbit with a measured K.
        nearby=[r for r in ps[n] if abs(number(r['pl_orbper'])/p-1)<.24]
        def rank(x):
            ep=abs(np.log(number(x['pl_orbper'])/p))
            dm=abs(np.log(max(.001,number(x['pl_bmassj'],mp))/mp)) if mp>0 else 0.
            return (ep>.0001,dm>.01,ep+.05*dm, x['default_flag']!='1')
        nearby.sort(key=rank)
        def first(*cols):
            return next((r for r in nearby if all(np.isfinite(number(r[k])) for k in cols)),{})
        exact=nearby[0] if nearby else {}
        amp=first('pl_rvamp')
        epoch=first('pl_orbtper','pl_orblper')
        ecc=number(first('pl_orbeccen').get('pl_orbeccen'),eb)
        e=np.clip(ecc,.002,.972)
        w=np.deg2rad(number(epoch.get('pl_orblper'),0.))
        M=(C*(REF-number(epoch.get('pl_orbtper'),REF))/number(epoch.get('pl_orbper'),p))%C
        pm=first('pl_msinij')
        mm=number(pm.get('pl_msinij'))
        k=number(amp.get('pl_rvamp'))
        how='K'
        if not (k>0):
            if mm>0:how='projected';k=rv_amp(p,m,mm,e)
            elif mp>0:
                inc=number(exact.get('pl_orbincl'),number(v['pl_orbincl']))
                how='reported_i' if np.isfinite(inc) else 'unresolved_M'
                ci=np.cos(np.deg2rad(inc)) if np.isfinite(inc) else 0.
                k=rv_amp(p,m,mp,e,ci)
            elif not target:continue
            else:raise ValueError(n)
        if not target and (k<2 or p>1e5):continue
        def err(rec,col,defv):
            plus=number(rec.get(col+'err1'))
            minus=number(rec.get(col+'err2'))
            return (abs(plus)+abs(minus))/2 if np.isfinite(plus+minus) else defv
        a0=number(a.get('fig_au'),number(v['pl_orbsmax'],axis(p,m,mp)))
        row=dict(star=paper[h]['star'],host=h,planet=n,role=role,snapshot=int(n in dif and dif[n]['membership']!='plot_only'),
              clean=a.get('clean',''),fig_au=a.get('fig_au',''),fig_mj=a.get('fig_mj',''),fig_type=a.get('ps_provenance',''),
              default_au=v['pl_orbsmax'],default_mj=v['pl_bmassj'],default_p=v['pl_orbper'],default_type=v['pl_bmassprov'],
              seed_p=p,seed_e=e,seed_w=w%C,seed_M=M,seed_K=k,source_K=how,seed_msini=fromK(p,m,k,e),reported_msini=mm,
              dp=err(exact,'pl_orbper',.05*p),dK=err(amp,'pl_rvamp',.15*k),de=err(exact,'pl_orbeccen',.10),
              pK=amp.get('pl_orbper',''),pPhase=epoch.get('pl_orbper',''),seed_a=a0,
              p_ref=exact.get('pl_refname',''),amp_ref=amp.get('pl_refname',''),phase_ref=epoch.get('pl_refname',''))
        anchors.append(row);used.add(n)
    assert not (focus-used)
    anchors.sort(key=lambda r:(int(r['star']),float(r['seed_p'])))
    save(out/'anchors.csv',anchors)
    save(out/'references.csv',[r for r in rows if r['pl_name'] in used])
    save(out/'external_checks.csv',compare.values())
    save(out/'inclusion.csv',dif.values())
    save(out/'query_ps.csv',[dict(sha256=sha(temp/'orbit_ps.csv'),n=len(rows))])
    from collections import Counter
    print(len(active),'hosts',Counter(r['role'] for r in anchors),Counter(r['source_K'] for r in anchors if r['role']=='plot'))
    print('orbits per system:',Counter(map(len,groups(anchors,'star').values())))
    print('inspect',[(r['planet'],r['source_K'],round(r['seed_msini'],2)) for r in anchors if r['role']=='plot' and (r['source_K']=='unresolved_M' or r['seed_msini']>18 or r['seed_msini']<.28)])
if __name__=='__main__':run(*map(Path,sys.argv[1:]))
