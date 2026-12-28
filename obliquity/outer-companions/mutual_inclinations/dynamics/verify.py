"""Independent consistency checks for the data snapshots and pilot results."""
from physics import *
from collections import Counter
import json,os,hashlib,platform
import scipy,matplotlib
from scipy.stats import spearmanr,fisher_exact
from pathlib import Path
from wide import c,fit,response
from cone import rotate
def get(s):return read(HERE/(s+'.csv'))
def close(a,b):np.testing.assert_allclose(a,b,atol=2.e-10,rtol=2.e-9)
def check():
    assert __debug__
    print('Python',platform.python_version(), 'NumPy',np.__version__,'SciPy',scipy.__version__,'Matplotlib',matplotlib.__version__)
    meta=json.loads((HERE/'sources.json').read_text())
    for a in meta['prior_reductions']+meta['literature_inputs']:assert (HERE/a).is_file()
    for key in ['nasa','esa']:
        for k,v in meta[key]['queries'].items():
            rr=read(HERE/k);assert rr and set(rr[0])==set(v.split(' ',1)[1].split(' FROM ' if key=='esa' else ' from ')[0].split(','))
            assert all(None not in r and None not in r.values() for r in rr)
    A=by(HERE/'host_limits.csv');V=by(HERE/'host_environment.csv')
    T,G,S=readstars()
    assert len(T)==374 and len(G)==len(S)==303 and len(V)==len(A)==262 and set(A)==set(V)
    assert {h for h in S if int(S[h]['use'])}==set(A)
    for h,a in A.items():
        assert a['source_id']==V[h]['source_id']==G[h]['source_id']==S[h]['source_id']
        assert a['motion_flag']==S[h]['outcome']==V[h]['motion_flag']
    du=[num(a['Prot_over_Pmax']) for a in A.values() if a['Prot_over_Pmax']]
    print('Snapshot checks and 262 IDs passed. Prot over Pmax above unity',sum(x>1. for x in du),'of',len(du))
    out=by(EPOCH/'gaia_hosts.csv')
    data=dict(np.load(HERE/'paired.npz'));small=dict(np.load(HERE/'small.npz'))
    assert data['valid'].sum()*6==799398 and small['valid'].sum()*3==100581
    assert set(data['host'])==set(A)
    index={h:i for i,h in enumerate(data['host'])}
    assert set(small['host'])=={h for h in A if A[h]['direct_mass_and_vsini']==A[h]['high_angle']=='1'}
    for field in ['period','ecc','cosi','valid','hit','recovery']:
        v=data[field][[index[h]for h in small['host']]]
        z=small[field]
        if z.ndim==3:v=v[:,:3];z=z[:,3:]
        assert np.array_equal(v,z)
    records=0
    masses=data['mass'].tolist()
    for r in read(EPOCH/'nonannual_injections.csv'):
        if r['host'] not in index:continue
        i=index[r['host']];k=masses.index(float(r['mass_mj']))
        v=data['period'][i]/num(r['period_center_yr'])
        w=data['valid'][i]&(v>=2**-.5)&(v<2**.5)
        assert (w.sum(),data['hit'][i,k,w].sum(),data['recovery'][i,k,w].sum())==tuple(int(r[p]) for p in ('n','flagged','period_recovered'))
        records+=1
    assert records==6288
    print('Reaggregated all 6,288 cells, 799,398 valid original trials and 100,581 additional paired low-mass trials')
    assert len(get('joint'))==19 and len(get('gaia'))==16 and len(get('cone_hosts'))==1005
    assert len(get('continuous_hosts'))==13*2*2*6
    for r in get('joint'):
        s=star(T[r['inner']]); mass=num(r['mass_mj']);P=num(r['Pouter_day']);e=num(r['ecc_outer'])
        g,B,C,q,pc,gr=core(s,mass,P,e)
        close(pc,num(r['Pcrit_day']));close(eps((g,B,C,q),pc),1.)
        alt=.75*mass*JUP/(s[0]+mass*JUP)*s[-1]/P**2/(1-e*e)**1.5
        close(alt*365.25e6,num(r['g_per_myr']))
    for h in ['WASP-8','HAT-P-11','HAT-P-7']:
        a=A[h];center=core(star(T[a['planet']]),10.,num(a['Pout_min_window_day']),.7)
        close(eps(center,num(a['Pmax_day'])),num(a['eps_cap']))
    # Right angles, zero rotation and 180-degree spin reversals.
    lam,si,dot=rotate(np.pi/2,np.array([[1.]]),np.zeros((1,3)),np.array([[0.,np.pi/2,np.pi]]))
    close(lam.ravel(),[0,90,180]);close(si,1);close(dot,0)
    for r in get('transit_drift'):
        a=A[r['host']];m=num(r['outer_mass_mj'])*JUP;e=num(r['eccentricity'])
        val=np.pi*.75*num(r['a_Rstar'])*m/(num(a['Msun'])+m)*num(a['Pinner_day'])/365.25/num(r['outer_year'])**2/(1-e**2)**1.5
        close(val,num(r['outer_max_abs_dbdt_yr']));assert num(r['ratio_minus2err_to_max'])>5.
    for key,name in [('planet9','joint'),('all12','joint'),('Gaia16','gaia')]:
        t=[r for r in get(name) if r['abs_lambda'] and (key!='planet9' or num(r['mass_mj'])<13)]
        for rec in get('ranks'):
            if rec['sample']!=key:continue
            m=rec['metric'];x,y=zip(*[(num(r['abs_lambda']),num(r[m])) for r in t if r[m]])
            close(spearmanr(x,y)[0],num(rec['rho']))
    print('Torque identity, 19 critical periods, analytic cone, 9 drift bounds and 18 measured rank tests passed')
    def check_count(v,r,observed,expected,upper):
        u=np.asarray(v)
        assert np.all(np.isfinite(u)&(u>=0)&(u<=1))
        close(u.sum(),num(r[expected]))
        pmf=np.ones(1); f=num(r[upper])
        for p in f*u:pmf=np.convolve(pmf,[1.-p,p])
        close(pmf.sum(),1.);close(np.arange(len(pmf))@pmf,f*u.sum())
        cdf=sum(pmf[:observed+1])
        if f<1.:close(cdf,.05)
        else:assert cdf>=.05-1.e-10
    for rec in get('cone_summary')+get('cone_matched')+get('continuous_tests'):
        keys=rec['host_names'].split(' | '); assert len(set(keys))==len(keys)==int(rec['hosts'])
        if 'window' in rec:
            z=[r for r in get('continuous_hosts') if all(r[k]==rec[k]for k in ('window','mass_grid_mj','model'))]
            bound='conditional_upper95'
        else:
            z=[r for r in get('cone_hosts')if r['scenario']==rec['scenario']];bound='q95'
        v=[num(r['efficiency']) for r in z if r['host'] in keys]
        k=sum(int(A[h]['motion_flag']) for h in keys);assert len(v)==len(keys) and int(rec['observed'])==k
        check_count(v,rec,k,'expected',bound)
    b=by(HERE/'matched_hosts.csv')
    assert len(b)==13 and [h for h in b if int(b[h]['motion_flag'])]==['HAT-P-11']
    assert max(num(r['mass_inner_mj']) for r in b.values())<.22
    assert all(num(r['min_effective'])>=32 and min(num(r[x]) for x in ['log_giant_ess','log_small_ess'])>100 for r in b.values())
    for r in get('matched_checks'):
        hosts=r['hosts'].split(' | ')
        if not set(hosts)<=set(b):continue
        for mass in ['giant','small']:
            v=[num(b[h][r['mass_prior']+'_'+mass])for h in hosts]
            check_count(v,r,int(r['observed']),'expected_'+mass,'conditional_upper_'+mass)
    print('Poisson-binomial distributions and 95% endpoints checked by full polynomial convolution')
    ne={}
    for f in HERE.glob('neighbor_*.csv'):ne.update(by(f,'source_id'))
    assert len(ne)==1631
    assert len(get('binary_angles'))==31 and len(get('motion_inputs'))==68
    for p in get('neighbors'):
        assert A[p['host']]['source_id']==p['host_id'] and p['neighbor'] in ne
    for r in get('environment'):
        a,b0,h,l=[int(r[k])for k in ('flag_high','flag_low','Nhigh','Nlow')]
        close(fisher_exact([[a,h-a],[b0,l-b0]])[1],num(r['Fisher']))
    for r in get('binary_tests'):
        s=[a for a in get('binary_angles')if a['host'] in r['hosts'].split(' | ')]
        x=[num(a['abs_lambda'])for a in s];y=[num(a['gamma_folded_deg'])for a in s]
        close(spearmanr(x,y)[0],num(r['rho']))
    C=by(HERE/'curvature.csv')
    assert sum(num(r['BH_q'])<=.05 for r in C.values())==9
    assert not any(num(r['BH_q'])<=.05 and not int(r['gaia_signal']) for r in C.values())
    assert len(get('wide_grid'))==298
    for r in get('wide_test'):
        assert .008<num(r['validation_false_alarm'])<.012
        if r['method']=='reference':close(num(C[r['host']]['alpha_perp']),num(r['alpha_perp']))
    print('1,631 sources include all targets. Environment counts, binary ranks, broad acceleration and held-out noise checks passed')
    old=os.getcwd();os.chdir(EPOCH.parent);vis=c.epochs();os.chdir(old)
    for h in ('GJ 436','GJ 3090'):
        r=out[h];o=c.system({'period_d':num(r['period_d'])},vis[r['source_id']])
        m=np.array([num(r['pmra']),num(r['pmdec'])]);m/=np.linalg.norm(m)
        east,north=o['E']/o['s'],o['N']/o['s']
        d=np.column_stack([o['q'],(east*m[0]+north*m[1])*o['t']**2/2.,(-east*m[1]+north*m[0])*o['t']**2/2.])
        W=np.linalg.pinv(d)[-1]
        M=num(r['star_msun']);dist=num(r['dist_pc'])
        # Unit check using a face-on circular orbit starting east, then north.
        resp,P,alpha=response(o,W,M,dist,6.8,.55,1.,0.,0.,0.,0.)
        dt=2.*np.pi*(o['t']/P)
        expected=np.linalg.lstsq(d,alpha*(np.cos(dt)*east+np.sin(dt)*north),rcond=None)[0][-1]
        close(resp.item(),expected)
        close(W@o['z'],num(C[h]['alpha_perp']))
    print('Independent circular orbit projections at both nearby stars passed')
    from projected import maximum
    assert len(get('forecast'))==70 and len(get('pole_ranks'))==12
    # Compare the analytic maximum over all sky nodes with a direct sweep.
    t=np.linspace(-np.pi,np.pi,20001)
    for i,j in [(0.,.75),(.45,.98),(1.5,1.7),(1.9,.65),(2.8,2.4),(np.pi/2,np.pi/2)]:
        a=np.cos(i)*np.cos(j);b=np.sin(i)*np.sin(j)
        u=maximum(np.array([a]),np.array([b]))[0]
        brute=np.max(np.abs(b*np.sin(t)*(a+b*np.cos(t))))
        assert abs(u-brute)<5.e-8
    for r in get('forecast'):
        assert num(r['db10_50'])<=num(r['db10_node_max_50']) and num(r['db10_50'])<=num(r['db10_95'])
        if not r['duration_s_per_b']:continue
        a,k,b=[num(r[x])for x in ['a_over_R','one_plus_rp_over_R','bcirc']]
        p=num(T[r['inner']]['pl_orbper'])*86400.
        fun=lambda x:p/np.pi*np.arcsin(np.sqrt((k*k-x*x)/(a*a-x*x)))
        slope=abs(fun(b+1.e-5)-fun(b-1.e-5))/2.e-5
        assert np.isclose(slope,num(r['duration_s_per_b']),rtol=5.e-7)
        close(num(r['duration_sec10_50']),num(r['duration_s_per_b'])*num(r['db10_50']))
    print('70 transit forecasts checked against a direct node sweep and numerical duration derivatives')
    for p in [HERE/'README.md',HERE/'METHODS.md']:
        for x in re.findall(r'\]\(([^)]+)\)',p.read_text()):
            if x.startswith(('http:','https:','#')):continue
            assert (HERE/x.split('#')[0]).exists(),x
    assert (HERE/'sensitivity.png').read_bytes()[:8]==b'\x89PNG\r\n\x1a\n'
    print('Links and static plot present. All checks passed.')
if __name__=='__main__':check()
