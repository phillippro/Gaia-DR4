"""Evidence audit for long perturbations and historical constraints.

All log evidences are relative to the same constants only for identical
observations. Never multiply Tycho-1 and Tycho-2. The original and
tempered historical paths are two estimates of one integral.
"""
from path_view import *
def normcat(k,c):
    if c=='none':return None
    tag,s,*t=c.split('_')
    return (tag,float(s),int(k=='w13' and not t))
def frames(d):
    corrected={(r['key'],r['dest'],r['rv']):r for r in read('results/bright_adjusted.csv')}
    historical={}
    for r in read('results/historical_prediction.csv'):
        code=(r['key'],r['frame'],r['rv'],r['catalog'],float(r['extra']),int(r['mean_fast']))
        assert code not in historical
        historical[code]=r
    def base(k,f,m,c='none'):
        code=k,f,m
        if code in corrected:
            row=corrected[code]
            value=float(row['logZ']);flag=max(int(row['warning']),int(row['source_flag']))
        elif code in d:
            row=d[code];value=row['log_joint'];flag=row['warning']
        else:return None,1
        if c!='none':
            q=historical.get(code+normcat(k,c))
            if not q:return None,1
            value+=float(q['logz']);flag=max(flag,int(q['combined_warning']))
        return value,flag
    return base
def relative(row,base):
    k,m,f,c=row['key'],row['rv'],row['dest'],row['catalog']
    if k=='w13':system='nohip';ext=f.replace('nohip_wideacc','').replace('nohip','')
    if k=='w03':system='nohip';ext=''
    if k=='w07':
        system='nohip' if f.startswith('nohip')else 'orbitacc'
        ext=f[len(system):]
    for tag,out in [('tight',system+ext),('medium',('nohip_'if system=='nohip'else '')+'accel'+ext),
                    ('loose',('nohip_'if system=='nohip'else '')+'wideacc'+ext)]:
        z,w=base(k,out,m,c)
        if z is None:continue
        row['vs_'+tag]=row['total']-z
        row[tag+'_flag']=max(w,row['warning'])
def combine_B(g,r,t):
    for k in ('short','wide'):
        if len(floats(g,'B_'+k))!=len(g):continue
        r['add_B_'+k]=plus(g,'B_'+k,t)
        r['sd_B_'+k]=rms(g,'B_'+k)
        r['ess_B_'+k]=min(floats(g,'ess_'+k))
        r['B_flag_'+k]=int(r['sd_B_'+k]>.03 or r['ess_B_'+k]<150)
def reduced(src,base,spacing):
    rows=[]
    for idx,g in labels(src,'key rv frame dest law catalog'):
        assert len(g)==6,(idx,len(g))
        k,m,f,t,x,c=[idx[i]for i in ('key','rv','frame','dest','law','catalog')]
        q=temper_qa(g,'logz')
        v,w=base(k,f,m)
        assert v is not None,(k,f,m)
        r=dict(**idx,**q,origin=v,source_flag=w,delta_base=avg(g,'base'),predict=q['Z']-avg(g,'base'),
               pred_sd=rms(g,'predict'),ess_min=min(floats(g,'ess')),peak=max(floats(g,'peak')),
               velocity=max(floats(g,'velocity')),exposure=max(floats(g,'exposure')),parity=max(floats(g,'parity')),
               total=v+q['Z'],spacing=int(spacing),physical_A=int(x.startswith('A')and 'novel'not in x))
        r['fit_only_flag']=r['warning']
        r['warning']=int(w or q['warning']or r['ess_min']<150 or r['peak']>.04 or r['pred_sd']>.20)
        assert r['velocity']<1.e-4 and r['parity']<1.e-9 and r['exposure']<.01
        assert max(abs(float(z['logz'])-float(z['base'])-float(z['predict']))for z in g)<1.e-7
        stats(r,g,'Plo Phi elo ehi Mlo Mhi B0 guard guard_prior planet bd star')
        if spacing:
            stats(r,g,'spacing')
            if r['spacing']==5.:assert abs(r['guard']-1.)<1.e-7 and r['guard_prior']==1.
        if len(floats(g,'screen_Z'))==len(g):
            r.update(screen_total=v+avg(g,'screen_Z'),screen_sd=rms(g,'screen_Z'),
                     screen_count=min(float(z['ess'])*float(z['guard'])for z in g))
            r['screen_warning']=int(r['screen_sd']>.25 or r['screen_count']<150 or r['warning'])
        quant(r,g,'P K e mA mB alpha ainner axis ratio ja jb pi m0 P0 i delta_v slope28')
        combine_B(g,r,'logz')
        relative(r,base)
        rows.append(r)
    return rows
def old_joint(files0,src,main,base):
    # Pair each posterior update with the exact evidence in its own run.
    prev={(r['law'],r['catalog'],r['rep']):r for r in files0}
    assert len(prev)==240
    lookup={(r['law'],r['catalog']):r for r in main if r['key']=='w13'and r['frame']=='nohip_wideacc'and r['dest']=='nohip'}
    dest=[]
    for q in src:
        p=prev[q['law'],'none',q['rep']]
        x=prev[q['law'],q['catalog'],q['rep']]
        assert q['frame']==p['frame']and q['dest']==p['dest']and abs(float(q['direct'])-float(x['predict']))<1.e-6
        q['logz']=float(p['logz'])+float(q['predict'])
        q['ess_anchor']=p['ess_anchor']
    for idx,g in labels(src,'key rv frame dest law catalog'):
        assert len(g)==6
        ref=lookup[idx['law'],idx['catalog']]
        k=lookup[idx['law'],'none']
        r=dict(**idx,**temper_qa(g,'logz'),origin=k['origin'],source_flag=k['warning'],direct=ref['total'],
              direct_flag=ref['warning'],direct_ess=ref['ess_min'],predict=avg(g,'logz')-k['Z'],pred_sd=rms(g,'predict'),
              velocity=max(floats(g,'velocity')),max_gap=max(map(abs,floats(g,'err'))))
        # Retain a separate acceptance diagnostic even for a path whose
        # worst stage narrowly misses the 10% working target.
        r['warning']=max(r['warning'],k['warning'])
        r['total']=k['origin']+r['Z']
        r['delta_direct']=r['total']-ref['total']
        stats(r,g,'guard planet bd star')
        quant(r,g,'P M e K a alpha ratio pi ja jb P0 m0 delta27 dv28 dv29 dv30 dv32 dv35')
        stats(r,g,' '.join(i for i in g[0]if i.startswith('p')and '_' in i))
        combine_B(g,r,'logz')
        relative(r,base)
        dest.append(r)
    assert len(dest)==10
    summary('hd76945_history_joint',dest)
    return dest
def comparisons(rows,old,spacing=False):
    out=[]
    for tag,pool in [('raw',rows),('refit',old)]:
        for code,g in labels(pool,'key frame dest rv catalog'):
            k=code['key'];laws={u['law']:u for u in g}
            assert len(laws)==len(g)
            if spacing:
                # A/BC comovement comparison is referenced to two
                # different trajectories through the same likelihood.
                for sep in [3,5]:
                    for law in ('A-very-g','A-very-planet-g'):
                        x=laws.get(law+str(sep))
                        if x is None:continue
                        out.append(dict(**code,path=tag,law=x['law'],physical_A=x['physical_A'],lnZ=x['total'],warning=x['warning'],
                                     vs_tight=x['vs_tight'],vs_medium=x.get('vs_medium',''),guard5=x['guard'],
                                     P50=x['P50'],mA50=x['mA50'],add_B_wide=x['add_B_wide']))
                continue
            for a,b in [('A','BC'),('AC','B'),('A','A-planet'),('A-bd','A-planet'),('A-star','A-planet'),('A','A-very'),('A','A-lowe'),('A','A-novel')]:
                x=laws.get(a);y=laws.get(b)
                if not x or not y:continue
                out.append(dict(**code,path=tag,x=a,y=b,log_ratio=x['total']-y['total'],warn_x=x['warning'],warn_y=y['warning'],
                                sd_x=x['sd'],sd_y=y['sd'],delta_B=x.get('add_B_wide',''),P50=x['P50'],mA50=x.get('M50',x.get('mA50',''))))
    summary('hd8291_hierarchy'if spacing else 'outer_comparison',out)
def main():
    d=fitall();base=frames(d)
    src=stack(prefix+'wide[ABCD]/fit*csv')
    assert len(src)==852 and len({r['seed']for r in src})==138
    rows=reduced(src,base,False)
    summary('outer_fit',rows)
    old=old_joint(stack(prefix+'wideA/fit*csv'),stack(prefix+'oldFull/fit*csv'),rows,base)
    comparisons(rows,old)
    if '--spaced'in sys.argv:
        src=stack(prefix+'spaced/fit*csv')
        assert len(src)==96
        rows=reduced(src,base,True)
        summary('hd8291_spaced',rows)
        comparisons(rows,[],True)
if __name__=='__main__':main()
