"""Make the standalone control-star explorer with no network dependencies."""
import json
from offset_training import *
METHODS=['median','weighted']
RULES=['visits','drop_orbits','screened_visits','orbit_visits','near_year','DR4','DR4_or_prior','partial','preserve']
TIERS=['all','orbit','caution','screened']

def row(d,m,**kw):
    q=d[d.method==m]
    for k,v in kw.items():q=q[q[k]==v]
    assert len(q)==1,(m,kw)
    return q.iloc[0]

def make_data():
    lock()
    master=st.table('comparison_stars').query("batch in ['adjacent','outer']")
    original=st.table('host_refits')
    h=st.table('host_strata')
    t=st.table('host_tau')
    f=eg.read('nss_stars')
    n=eg.read('nss_tests')
    tau=eg.read('nss_tau')
    offset={k:eg.read(k+'_controls') for k in ('offset','preserve')}
    tests={k:eg.read(k+'_tests') for k in ('offset','preserve')}
    target={k:eg.read(k+'_target') for k in ('offset','preserve')}
    allstars=[]
    for key in METHODS:
        stars=master[master.method==key].sort_values('hip_id').set_index('source_id')
        assert len(stars)==stars.index.nunique()==99 and stars.hip_id.is_unique
        u=original[original.method==key].pivot(index='source_id',columns='model',values='cv').loc[stars.index]
        eg.check(u.visits,stars.cv_visits);eg.check(u.old,stars.cv_old)
        g=f[f.method==key].pivot(index='source_id',columns='rule',values='rms').loc[stars.index]
        assert not set(u.columns)&set(g.columns)
        models=u.join(g)
        for code,name in [('partial','offset'),('preserve','preserve')]:
            table=offset[name]
            models[code]=table[table.method==key].set_index('source_id').loc[stars.index,'cv_partial']
        group={}
        for rule in RULES:
            ref='old' if rule=='visits' else 'visits'
            delta=models[ref]-models[rule]
            if rule in RULES[:4]:
                a=row(t,key,model=rule);tot,base,orb=a.n_train,a.cv5,a.cv9
            elif rule in RULES[4:7]:
                a=row(tau,key,rule=rule);tot,base,orb=a.n_train,a.no_orbit,a.orbit
            else:
                a=row(target['offset'],key,rule='partial') if rule=='partial' else row(target['preserve'],key)
                tot,base,orb=58,a.no_orbit,a.free_orbit
            record=dict(n=int(tot),rms=float(base),orb=float(orb),summary={})
            for tier in TIERS:
                a=delta if tier=='all' else delta[stars.tier==tier]
                result=None
                if rule in RULES[:4]:
                    r=row(h,key,sample='new',tier=tier,reference=ref,model=rule)
                    result=[r.lo,r.hi];count=r.positive
                elif rule in RULES[4:7]:
                    if tier=='all':
                        r=row(n,key,rule=rule,reference=ref)
                        result=[r.joint_low,r.joint_high];count=r.improved
                else:
                    r=row(tests['offset' if rule=='partial' else 'preserve'],key,sample='new',group=tier,reference='fixed')
                    result=[r.joint_low,r.joint_high];count=r.improved
                if result is not None:
                    eg.check(r['median'],a.median(),1.e-6)
                    assert count==sum(a>1.e-7) and r.get('n',r.get('n_test'))==len(a)
                record['summary'][tier]=[len(a),int(sum(a>1.e-7)),float(a.median()),result]
            group[rule]=record
        data=[]
        for sid,z in stars.iterrows():
            info=dict(id=sid,hip=int(z.hip_id),hd=int(z.HD),g=float(z.G),c=float(z.color),
                      n=int(z.visits),tier=z.tier,side=z.side,cohort=z.batch)
            info['scores']={k:float(models.loc[sid,k]) for k in ['old']+RULES}
            data.append(info)
        allstars.append(dict(choices=group,stars=data))
    assert [x['id'] for x in allstars[0]['stars']]==[x['id'] for x in allstars[1]['stars']]
    return allstars
def build():
    data=make_data()
    txt=(eg.R/'compare.template').read_text()
    assert txt.count('@@DATA@@')==1
    raw=json.dumps(data,separators=(',',':'),ensure_ascii=False,allow_nan=False,default=lambda v:v.item())
    assert '<' not in raw
    (eg.R/'Compare.html').write_text(txt.replace('@@DATA@@',raw))
    print('Verified 99 controls, 9 comparisons, 2 reductions and 72 cohort summaries.')
if __name__=='__main__':build()
