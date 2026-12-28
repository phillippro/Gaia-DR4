"""Cross-survey audits. Numerical matches here do not supply independent discoveries."""
from shared import *
from likelihood import *
from scipy.optimize import linear_sum_assignment
def zhang():
    stars=read(D/'rv_stars.csv')[:1167]
    aliases=by([u for u in stars if u['dr4']],'dr4')
    data=read(D/'zhang_hosts.tsv')
    tracks=groups(read(D/'zhang_orbits.tsv'),'host')
    rv_modes=groups(read(R/'rv_modes.csv'),'host')
    q=by(read(R/'masses.csv'),'planet')
    field=set(r['source_id'] for r in read(D/'field_events.csv'))
    assert len(data)==70 and sum(len(v) for v in tracks.values())==159
    members=[];paired=[]
    for star in data:
        h=star['host'];dr4=star['source_id']
        other=aliases.get(dr4,{})
        host=other.get('host','')
        orbits=tracks[h]
        benchmarks=rv_modes.get(host,[])
        members.append(dict(zhang=h,dr4=dr4,main_host=host,primary=other.get('primary',''),orbits=len(orbits),
                     in_443=int(dr4 in field),pair_A4=star['pair_A4'],n_plot=sum(v['role']=='plot' for v in benchmarks)))
        if not benchmarks:continue
        cost=abs(np.log(arr(orbits,'P_days')[:,None]/arr(benchmarks,'seed_p')))
        row,col=linear_sum_assignment(cost)
        for i,j in zip(row,col):
            z=orbits[i];b=benchmarks[j]
            f=q.get(b['planet'],{})
            match=abs(float(b['seed_p'])/float(z['P_days'])-1)
            rec=dict(zhang=h,planet_zhang=z['planet'],dr4=dr4,our_host=host,our_label=b['planet'],role=b['role'],
                p_zhang=z['P_days'],p_reference=b['seed_p'],p_rv=b['p'],period_difference=match,
                within20=int(match<=.2),within05=int(match<=.05),angle_available=z['pole_reported'],
                m_zhang=z['m_jup'],low_zhang=float(z['m_jup'])-float(z['m_minus']),high_zhang=float(z['m_jup'])+float(z['m_plus']),
                m_min=b['msini'],method=f.get('method',''),m16=f.get('q16',''),m50=f.get('q50',''),m84=f.get('q84',''))
            if match<=.2 and f:
                zq=float(z['m_jup'])
                rec.update(ratio=float(f['q50'])/zq,overlap=int(float(f['q84'])>=rec['low_zhang'] and float(f['q16'])<=rec['high_zhang']),
                     mass_change=int((5<=zq<20)!=(5<=float(f['q50'])<20)))
            paired.append(rec)
    save(R/'zhang_hosts.csv',members);save(R/'zhang_matches.csv',paired)
    print('Zhang',sum(bool(u['main_host']) for u in members),'parent',sum(u['n_plot']>0 for u in members),'plot hosts',
       sum(v['in_443'] for v in members),'field events',flush=True)
    for kind in ['all','inclination_fit']:
        keep=[v for v in paired if v['within20'] and v['role']=='plot' and (kind=='all' or v['method']==kind)]
        print(kind,len(keep),'period matches',sum(v['within05'] for v in keep),'close',
             sum(v['overlap'] for v in keep),'interval overlaps',sum(v['mass_change'] for v in keep),'switches',
             'medians',np.median(arr(keep,'ratio')),flush=True)
    return members,paired

def cases(members,paired):
    stars=read(D/'rv_stars.csv')[:1167]
    m=by(stars,'host')
    match={t['our_label']:t for t in paired if t['within20'] and t['role']=='plot'}
    sd=read(R/'masses.csv')
    models=[];results=[]
    def replace_zhang(d):
        c=d.event
        for j,label in enumerate(d.keys):
            if label not in match:continue
            z=match[label];ids=d.owner==j
            mstar=number(m[z['our_host']]['msun'])
            u=rng('zhang',label).normal(size=ids.sum())
            mu=float(z['m_zhang'])
            q=mu+u*np.where(u>0,z['high_zhang']-mu,mu-z['low_zhang'])
            q=np.maximum(.3,q)
            c.q[ids]=q
            c.p[ids]=number(z['p_zhang'])
            c.a[ids]=axis(c.p[ids],c.m[ids],c.q[ids])
        return d
    group=[u['main_host'] for u in members if u['main_host']]
    field_overlap=[u for u in members if u['in_443']]
    for label in ('reference','replace_zhang','exclude_zhang','exclude_disputes'):
        kw={}
        if label=='exclude_zhang':kw['omit']=set(group)
        if label=='exclude_disputes':kw['omit']={t['our_host'] for t in match.values() if t['mass_change']}
        v=rdata(draws=160,blocks=2,**kw)
        if label=='replace_zhang':replace_zhang(v)
        t=Likelihood(v)
        for feat,band in [('fixed','planet'),('small_grains','planet'),('fixed','heavy')]:
            r=Joint(t).template(feat,band).report()
            results.append(dict(stress=label,**v.info(),**r))
        print(label,v.nstars,len(v.keys),round(results[-3]['doubling'],2),flush=True)
    save(R/'zhang_sensitivity.csv',results)
if __name__=='__main__':cases(*zhang())
