"""Verify and present the conditional measured-data screens. Standard Python."""
from pathlib import Path
import csv,math,sys
D=Path(__file__).resolve().parents[1]
H=D/'tables'/'hostlimits'
R=D/'results'
LEVEL=13.276704135987622
def read(path):
    with path.open(newline='') as h:return list(csv.DictReader(h))
def load(p,n):
    t=[r for name in sorted(H.glob(p+'.csv')) for r in read(name)]
    assert len(t)==n,(p,len(t),n)
    return t
def table(name,rows,write):
    p=R/(name+'.csv')
    keys=list(dict.fromkeys(k for r in rows for k in r))
    data=[{k:str(r.get(k,'')) for k in keys}for r in rows]
    if write:
        with p.open('w',newline='') as fp:
            w=csv.DictWriter(fp,keys);w.writeheader();w.writerows(data)
    else:
        existing=read(p)
        assert len(existing)==len(rows),name
        for i,(r,z) in enumerate(zip(data,existing)):
            assert r.keys()==z.keys()
            for key,v in r.items():
                if v!=z[key]:assert math.isclose(float(v),float(z[key]),abs_tol=1.e-13,rel_tol=1.e-11),(name,i,key,v,z[key])
def num(r,k):return float(r[k])
def per(r):return round(num(r,'period'),7)
def get(r,keys):return {k:r.get(k,'')for k in keys.split()}
def eq(a,b,tol=1.e-7):
    assert math.isfinite(float(a)) and math.isclose(float(a),float(b),abs_tol=tol,rel_tol=tol),(a,b)
def radius(r,tag):
    a,b,c,d=(float(r[tag+str(j)])for j in range(4))
    return .5*(math.hypot(a+d,c-b)+math.hypot(a-d,c+b))
def p4(v):return (1.+.5*v)*math.exp(-.5*v)
def fit(a):
    if a['rank']!='4':
        assert not a.get('upper_mj')
        return
    eq(num(a,'chi_before')-num(a,'chi_after'),num(a,'gain'))
    eq(a['p_fixed'],p4(num(a,'gain')),1.e-10)
    eq(radius(a,'fit'),num(a,'ang_mas'))
    eq(radius(a,'edge'),num(a,'mas_low'))
    assert 1.-1.e-9<=num(a,'upper_mj')/num(a,'lower_mj')<1.000604
    assert num(a,'direct_delta')<1.e-6
    eq(num(a,'k')*num(a,'upper_mj'),a['mas_high'])
def union(a,b):
    if a['resolved']=='0':return
    assert 1.-1.e-9<=num(a,'envelope_mj')/num(a,'attained')<=1.00108
    eq(num(a,'envelope_mj'),a['direct_top'],.002)
    eq(num(a,'union_mj'),max(num(a,'envelope_mj'),num(b,'upper_mj')))
def measured(write):
    names={r['id']:r['name']for r in read(R/'all_targets.csv')}
    f=load('meas_[0-9]*_fits',2856);a=load('meas_[0-9]*_all',272)
    w=load('meas_[0-9]*_waves',64);z=load('meas_[0-9]*_checks',150)
    assert max(abs(num(r,k))for r in w for k in ('coef_delta','orbit_delta','prediction'))<1.e-7
    assert all(r['converged']=='1'for r in z)
    assert len({r['hd']for r in f})==14
    assert [(r['hd'],per(r))for r in a if r['resolved']=='0']==[('206505',10.)]
    for r in f:
        fit(r)
        if r['mode']=='relB'and r['star']=='same':assert r['rank']=='0'
    fixed={(r['task'],per(r),r['mode'],r['star']):r for r in f}
    checked={(r['task'],per(r),r['star']):r for r in z}
    assert len(fixed)==len(f) and len(checked)==len(z)
    single=load('frequency_[0-9]*_single',544)
    singles={(r['task'],per(r),r['model']):r for r in single}
    surveys=load('frequency_[0-9]*_tests',64)
    full={(r['task'],r['model']):r for r in surveys if r['scope']=='grid'}
    assert len(full)==32 and len(singles)==544
    for r in surveys:
        n=int(r['n']);assert n==8192
        eq(r['p_max'],(int(r['exceed'])+1)/(1+n))
        eq(r['p_local_4'],p4(num(r,'observed')))
        assert num(r,'lower')<=int(r['exceed'])/n<=num(r,'upper')
        eq(r['fp_normal'],80./8192)
        assert 0<=num(r,'fp_A')<=1.
    for r in single:
        q=fixed[r['task'],per(r),'full',r['model']]
        if q['rank']=='4':eq(q['gain'],r['observed'],1.e-5)
        assert 0<num(r,'p_selected')<=num(r,'p_max')<=1.
        assert num(r,'p_max')+1.e-10>=num(full[r['task'],r['model']],'p_max')
    result=[]
    for e in sorted(a,key=lambda r:(int(r['task']),per(r))):
        t=e['task'];p=per(e)
        no=fixed[t,p,'full','absent'];same=fixed[t,p,'full','same']
        union(e,no)
        row=dict(system=names[e['hd']],**get(e,'hd task version period mb k hill_ok resolved trials worst envelope_mj union_mj'))
        row.update(rank=same['rank'],absent=no.get('upper_mj',''),same=same.get('upper_mj',''),
                   rel_rank=fixed[t,p,'relB','same']['rank'])
        for key in ('noGaia','noAst','noRV','noC','noCnoGaia'):
            q=fixed.get((t,p,key,'same'),{})
            row[key]=q.get('upper_mj','')
        for key in ('absent','same'):
            q=singles[t,p,key]
            row[key+'_p4']=q['p_local_4'] if row['rank']=='4' else ''
            row[key+'_search']=q['p_max']
            row[key+'_edge_error']=checked.get((t,p,key),{}).get('edge_minus_target','')
        row['inside_cap']=int(bool(row['union_mj']) and float(row['union_mj'])<=.1*float(row['mb']))
        result.append(row)
    table('host_measured',result,write)
    caps=load('cap_[0-9]*_tests',32);summary=[]
    assert len(set((r['task'],r['model'])for r in caps))==32
    for r in sorted(caps,key=lambda x:(int(x['task']),x['model'])):
        g=full[r['task'],r['model']]
        eq(r['free'],g['observed']);eq(r['free_period'],g['peak'])
        assert r['freq']==g['probes'] and r['n']==g['n']=='8192'
        assert num(r,'mass')<=num(r,'cap')+1.e-6
        assert num(r,'at_free')<=num(r,'gain')<=num(r,'gain_max')<=num(r,'free')+1.e-6
        assert num(r,'gain_max')-num(r,'gain')<1.1e-6
        assert r['noise_min']==r['noise_max'] and r['A_min']==r['A_max']
        assert 0<=int(r['noise_min'])<=8192 and 0<=int(r['A_min'])<=8192
        s=dict(system=names[r['hd']],**get(r,'hd task case model freq free_period free_mass free at_free cap peak mass gain gain_max n noise_min A_min'))
        s.update(unrestricted_p=g['p_max'],unrestricted_A_rate=g['fp_A'],
                 noise_p=(1+int(r['noise_min']))/8193,A_tail=(1+int(r['A_min']))/8193,
                 mass_feasible=int(num(r,'free_mass')<=num(r,'cap')),at_cap=int(num(r,'mass')>=num(r,'cap')-.00001))
        summary.append(s)
    table('host_peaks',summary,write)
    print('Replayed',len(result),'periods and',len(summary),'peak calibrations')
def epsilon(write):
    f=load('indi_*_fits',836);a=load('indi_*_all',380)
    assert len({r['case']for r in f})==11
    for r in f:
        fit(r)
        if r['case']=='noabs'and r['other']=='same':assert r['rank']=='0'
    assert max(abs(float(r.get('edge_error')or 0.))for r in a+f)<.157
    fixed={(r['case'],r['host'],per(r),r['other']):r for r in f}
    result=[];reference=read(D/'provenance/reference_epsilon_indi_tests.csv')
    match=[]
    for e in sorted(a,key=lambda r:(r['host'],per(r),r['case'])):
        host=e['host'];p=per(e)
        no=fixed[e['case'],host,p,'absent'];same=fixed[e['case'],host,p,'same']
        union(e,no)
        row=get(e,'case host period ma mb plx years Ba Bb images k trials worst envelope_mj union_mj')
        row.update(absent=no['upper_mj'],same=same['upper_mj'],rel_rank=fixed['noabs',host,p,'same']['rank'],
                   err_absent=no.get('edge_error',''),err_same=same.get('edge_error',''),err_envelope=e.get('edge_error',''))
        if e['case']=='legacy':
            for z in reference:
                if z['model']=='joint'and z['host']==host and abs(num(z,'period_d')-p)<1.e-6:
                    for key in ('gain','best_mj','upper_mj'):eq(z[key],no[key],.001)
                    match.append(dict(host=host,period=p,pinned=z['upper_mj'],replay=no['upper_mj'],gain=z['gain'],replay_gain=no['gain']))
        result.append(row)
    assert len(match)==12
    table('host_indi',result,write)
    table('host_indi_replay',match,write)
    print('Replayed',len(result),'epsilon Indi controls and',len(match),'pinned comparisons')
def stress(write):
    out=load('stress_[0-9]*',492)
    q=load('profile_[0-9]*_summary',48)
    assert len({(r['trial'],per(r))for r in out})==len(out)
    assert len({(r['task'],per(r),r['option'])for r in q})==48
    for r in out:
        eq(r['union'],max(num(r,'absent'),num(r,'envelope_mj')))
        assert int(r['resolved'])==1
        assert all(r.get(k+'_ok','') in ('','1')for k in ('absent','same','opposing'))
    for r in q:
        assert r['ok']==r['contrast_converged']=='1'and abs(num(r,'error'))<1.e-6
        eq(num(r,'edge_chi')-num(r,'chi'),LEVEL)
        eq(num(r,'change'),num(r,'crossing')/num(r,'first')-1.)
    table('host_nonlinear',sorted(q,key=lambda r:(int(r['task']),per(r),r['option'])),write)
    table('host_stress',sorted(out,key=lambda r:(int(r['trial']),per(r))),write)
    print('Replayed',len(out),'calibration and eccentricity tests and',len(q),'profile crossings')
def witness(r):
    b=[float(r['a'+str(i)]) for i in range(6)]
    c0=sum(x*x for x in b[::2]);c1=sum(x*x for x in b[1::2])
    eq(c0,c1,1.e-8)
    eq(sum(x*y for x,y in zip(b[::2],b[1::2])),0.,1.e-8)
    assert 0<=c0<=1.+1.e-8
    eq(r['mass_a'],13.*math.sqrt(c0))
    eq(radius(r,'b'),r['achieved'])
    assert num(r,'ceiling')>=num(r,'achieved')-1.e-7
    eq(num(r,'stat')+float(r.get('regularization') or 0.),r['cut'],1.e-7)
def coherent(write):
    labels={r['id']:r['name']for r in read(R/'all_targets.csv')}
    f=sorted(load('joint_[0-9]*_limit',32),key=lambda t:int(t['job']))
    a=sorted(load('continuous_[0-9]*_limit',53),key=lambda t:int(t['job']))
    assert len(set(r['task']for r in a))==8
    out=[]
    for r in a+f:
        witness(r)
        eq(r['weight'],.25)
        eq(r['bracket'],num(r,'ceiling')/num(r,'achieved')-1.)
        assert num(r,'free_hi')>=num(r,'free_lo')-1.e-8
        assert num(r,'free_hi')<=1.000605*num(r,'free_lo')
        if 'eps' in r:
            assert num(r,'max_change')<=num(r,'eps')==.2
            assert 0<=num(r,'test_fraction')<1.
            assert int(r['grid'])==int(r['cells'])+17
            assert num(r,'bracket')<.023
            offset=.25*.01**2 if r['case']=='noRV' else 0.
            eq(num(r,'cut')-offset,15.09093065543)
            r.setdefault('regularization',0.)
        else:
            assert num(r,'proof')<1.e-6 and num(r,'orbit_error')<1.e-5
            eq(r['cut'],14.9610370271)
        upper=min(num(r,'free_hi'),num(r,'ceiling'))
        row=dict(system=labels[r['hd']],**get(r,'hd task case period mb ma plx k control free_lo free_hi free_period achieved'),
                 upper=upper,span=upper-num(r,'achieved'),angular=upper*num(r,'k'),cap=.10*num(r,'mb'),
                 within_cap=int(upper<.10*num(r,'mb')),**get(r,'period_lower mass_a period_upper grid job cut stat regularization'))
        out.append(row)
    for t in set(r['task']for r in a):
        q=[r for r in a if r['task']==t]
        first=q[0]['job'];part=read(H/f'continuous_{first}_partition.csv')
        assert len(part)==64
        x=.001
        for r in part:
            eq(r['start'],x,1.e-12)
            x+=int(r['count'])*num(r,'width')
            eq(r['end'],x,1.e-12)
            eq(num(r,'rate')*num(r,'width')/2.,num(r,'max_norm'))
            assert num(r,'max_norm')<=.2
        eq(x,.1,1.e-12)
        counts=sum(int(r['count'])for r in part)
        assert all(int(r['cells'])==counts for r in q)
    table('host_continuous',out[:len(a)],write)
    table('host_coherent_grid',out[len(a):],write)
    print('Verified',len(f)+len(a),'physical orbit pairs and',8*64,'frequency partitions')
def shapes(write):
    rows=sorted(load('shape_[0-9]*',504),key=lambda x:(per(x),num(x,'eB'),num(x,'phaseB'),num(x,'eA'),num(x,'phaseA')))
    assert len(set((r['period'],r['eA'],r['phaseA'],r['eB'],r['phaseB']) for r in rows))==504
    for r in rows:
        witness(r)
        assert int(r['pass_b'])==int(num(r,'b_apo')<=num(r,'b_limit'))==1
        assert int(r['pass_a'])==int(num(r,'a_apo')<=num(r,'a_limit'))
        eq(r['cut'],15.09093065543)
        assert (r['model']=='continuous')==(float(r['eA'])==0.)
    table('host_shapes',rows,write)
    base={per(r):r for r in read(R/'host_continuous.csv')if r['task']=='7'}
    x=[]
    for p in (100.,500.,600.):
        g=[r for r in rows if per(r)==p]
        assert len(g)==(424 if p==600. else 40)
        y=base[p]
        g.append(dict(achieved=y['achieved'],ceiling=y['upper'],period_lower=y['period_lower'],mass_a=y['mass_a'],
                      pass_a='',phaseA='0',phaseB='0',eA='0',eB='0',model='continuous'))
        for eb in (0.,.2,.4,.8):
            for ea in (0.,.4,.8):
                sub=[r for r in g if num(r,'eA')==ea and num(r,'eB')==eb]
                if not sub:continue
                assert len(sub)==(8 if ea else 1)*(8 if eb else 1)
                best=max(sub,key=lambda v:num(v,'achieved'))
                x.append(dict(period=p,eB=eb,eA=ea,n=len(sub),motion=best['model'],achieved=best['achieved'],
                              upper=max(num(v,'ceiling')for v in sub),minimum=min(num(v,'ceiling')for v in sub),
                              **get(best,'phaseA phaseB period_lower mass_a pass_a')))
    table('host_shape_summary',x,write)
    print('Verified',len(rows),'eccentricity combinations')

def build(write=False):
    measured(write);epsilon(write);stress(write);coherent(write);shapes(write)
if __name__=='__main__':build('--write' in sys.argv)
