"""Check the eccentricity grid, interacting examples and spectroscopy.
The reported pairs were chosen using the same sky data. These quantities
describe fixed examples, and do not estimate population fractions.
"""
from host_summary import H,read,load,eq,num,table,per,witness,get,R,D
import math,csv,sys,itertools
def geometry(write):
    h=load('hierarchy_[0-9]*',432)
    old=read(R/'host_shapes.csv')
    unrestricted={(v['job'],v['i']):v for v in old}
    s=[]
    for r in h:
        witness(r)
        assert r['pass_a']==r['pass_b']=='1'
        t=unrestricted[r['job'],r['i']]
        for key in 'job i period phaseA phaseB eA eB'.split():assert t[key]==r[key]
        assert num(r,'grid')<num(t,'grid')
        assert num(r,'achieved')<=num(t,'ceiling')+1.e-6
    for p in (100.,500.,600.):
        for e in ([0.,.2,.4,.8]if p==600. else [0.]):
            g=[r for r in h if per(r)==p and num(r,'eB')==e]
            assert len(g)==(16 if not e else 128)
            top=max(g,key=lambda v:num(v,'achieved'))
            q=[r for r in old if per(r)==p and num(r,'eB')==e and num(r,'eA')>0.]
            s.append(dict(period=p,eB=e,tests=len(g),all_upper=max(num(v,'ceiling')for v in q),
                          selected_upper=max(num(v,'ceiling')for v in g),**get(top,'achieved eA phaseA phaseB period_lower mass_a b_apo b_limit a_apo a_limit')))
    table('host_geometry',s,write)
    print('Geometric control',len(h))
def dynamics(write):
    z=sorted(load('example_[0-9]*',51),key=lambda v:int(v['job']))
    assert [int(v['job'])for v in z]==list(range(len(z)))
    result=[]
    for r in z:
        idx=int(r['job'])
        assert r['K_ok']=='1'
        if idx:
            assert num(r,'initial_delta')<1.e-7
            assert int(r['pass_T'])==int(num(r,'statistic')<=num(r,'cut'))
        rec=get(r,'job origin model sign P_A mass_a P_B mass_b ecc_b phase_b statistic cut pass_T K_chi N_chi score_at_refit status event integrated_yr wide_cycles min_peri max_change de tight_status tight_de N_ma N_mb N_plx A_apo A_limit B_apo B_limit start_errors')
        rec['delta_K']=num(r,'K_chi')-num(z[0],'K_chi')
        if r['N_ok']=='1':
            assert abs(num(r,'num_norm'))<1.e-6 and abs(num(r,'num_chi'))<1.e-5
            eq(num(r,'integrated_yr')/num(r,'wide_yr'),r['wide_cycles'])
            assert num(r,'de')<1.e-7
            if 'B'in r['model']:
                assert num(r,'tight_de')<1.e-7
                eq(math.exp(num(r,'N_x'+str(16+7*(len(r['model'])-1)+1)))*num(r,'N_mb'),r['mass_b'])
            if 'A'in r['model']:eq(math.exp(num(r,'N_x17')),r['mass_a'])
            rec.update(delta_N=num(r,'N_chi')-num(z[0],'N_chi'),
                       passes_geometric=int(all(r.get(k+'_geom','1')=='1'for k in ('A','B'))),
                       retained=int(r['status']==r.get('tight_status','retained')=='retained' and num(r,'wide_cycles')>99.999))
        else:
            assert r['status']=='encounter during observation span' and r['start_errors'].split()==['Encounter']*5
            rec.update(retained=0)
        result.append(rec)
    table('host_examples',result,write)
    print('Interacting examples',len(result),sum(r['retained']for r in result),'retained')
    return result
def spectra(write,result):
    h=read(H/'held_spectra.csv')
    base=h[0];assert base['job']=='0'
    assert {r['job']for r in h}=={r['job']for r in result if r['N_chi']}
    rows=[]
    for r in h:
        a=result[int(r['job'])]
        eq(r['direct_chi'],a['N_chi'])
        assert r['n_gaia']=='51'
        eq(r['delta_sky'],a['delta_N'])
        ds=[num(r,'cost_'+k)-num(base,'cost_'+k)for k in ('B0','B590','rel0','rel590')]
        hp=[num(r,k)for k in r if k.startswith('H_')]
        total=num(a,'delta_N')+ds[0]+num(r,'H_source1')
        eq(total,r['delta_total'])
        err=max(num(r,k)for k in r if k.startswith('error_'))
        rows.append(dict(**get(r,'job model origin sign ecc status gamma sd prediction_B d_kpic sigma_0 rvh delta_sky delta_K H_source1 delta_B delta_total'),
                         mass=a['mass_b'],retained=a['retained'],geometry=a['passes_geometric'],
                         quadrature=err,minimum=num(a,'delta_N')+min(ds)+min(hp),maximum=num(a,'delta_N')+max(ds)+max(hp)))
    table('example_spectra',rows,write)
    print('Predictions with B spectra',len(rows),'max integration sensitivity',max(r['quadrature']for r in rows))
    return rows
def build(write=False):
    geometry(write)
    result=dynamics(write)
    spectra(write,result)
if __name__=='__main__':build('--write'in sys.argv)
