"""Extract a fixed audit set and observed B scans from the parent project.
This step is only required when updating from the full survey checkout.
"""
from files import *
import hashlib
P=D.parent
inputs={}
def load(name):
    if name not in inputs:
        data=(P/name).read_bytes()
        inputs[name]=dict(file=str(name),bytes=len(data),sha256=hashlib.sha256(data).hexdigest())
    return read(P/name)
def index(f,col='key'):
    rows=load(f)
    z={r[col]:r for r in rows}
    assert len(z)==len(rows)
    return z
def join():
    meta=[];trials=[];measurements=[];ancestry=[];seen=set()
    overview=index('results/overview.csv','id')
    cold=index('results/cold_index.csv')
    for group,source,n in [('paired','Paired',14),('extended','Extension',11),('cold','Wide sample',34)]:
        keys=sorted(k for k,x in overview.items() if x['sample']==source)
        assert len(keys)==n
        tags=index(group+'/targets.csv')
        nss=index(group+'/input/nss.csv')
        if group=='cold':
            tests=load('results/cold_detection.csv');powers=load('results/cold_injections.csv')
        else:
            tests=load('results/'+group+'_nulls.csv')
            powers=load('results/'+group+'_recovery.csv')
        for k in keys:
            r=overview[k]
            assert r['period_days']=='10–300'
            for c in 'AB':
                i=r[c+'_id']
                assert i.isdigit() and i not in seen and i==tags[k][c.lower()+'_id']
                seen.add(i)
            status=cold[k]['status'] if k in cold else r['classification']
            info=cold[k]['alert']if k in cold else tags[k]['note']
            for mode in ['solo','shared','angle']:
                setting='common' if group=='paired'and mode=='shared'else mode
                a=[v for v in tests if v['key']==k and v['setting']==setting]
                if group=='cold':
                    t,=a
                    gates=load(f'cold/recovery/null_{k}_{setting}.csv')
                    assert float(t['dB'])==float(gates[0]['dB'])
                else:t=a[0];gates=a
                assert {z['law']for z in gates}=={'normal','planet','block3','sign'}
                assert all(z['dB']==t['dB']and int(z['n'])==8192 for z in gates)
                gate=max(gates,key=lambda r:float(r['B99']))
                cut=float(gate['B99'])
                if mode=='solo':
                    assert float(t['bleed'])<1.e-6
                    massA,massB=number(t,'MA','MB')
                    massok=massA>=.08*1047.35 and 15<=massB<=75
                    reference=massok and status==('standard'if group=='cold'else 'reference')
                    meta.append(dict(key=k,**keep(r,'system A_id B_id'),group=group,status=status,info=info,
                        **keep(t,'MA MB pi nA nB degree nss'),nss_site=nss.get(k,{}).get('body',''),
                        **keep(r,'B0 A0 AB_A source selection'),eligible=int(k!='w30'),mass_cut=int(k!='w30' and massok),
                        reference=int(reference)))
                    if reference:
                        assert k!='w30' and t['degree']=='2' and nss.get(k,{}).get('body','')!='B'
                        positions=[v for v in load(group+'/input/'+k+'.csv')if v['body']=='B'and v['mode']=='standard']
                        assert int(t['nB'])==len(positions)==len(set(v['transit_id'] for v in positions))
                        assert all(v['source_id']==r['B_id']and int(v['multi'])==0 and int(v['blended'])==0 for v in positions)
                        for v in positions:
                            measurements.append(keep(v,'key source_id transit_id t u v pf colour y scaled'))
                else:
                    assert number(t,'MA','MB')==[massA,massB]
                ancestry.append(dict(key=k,mode=mode,**keep(t,'dB PB jB bleed nfreq'),cut=cut,law=gate['law'],
                    n_null=t['n'],planet_cut=one(gates,law='planet')['B99'],passed=int(float(t['dB'])>cut)))
                for p in powers:
                    if p['key']!=k or p['setting']!=setting:continue
                    q,lo,hi=number(p,'q','lo','hi')
                    if q not in (.003,.01,.03,.1):continue
                    assert int(p['n'])==2048 and abs(float(p['b_threshold'])-cut)<1.e-8
                    assert (lo,hi)in [(10,30),(30,100),(100,300)] and abs(q*massB-float(p['m']))<1.e-9
                    def count(field):
                        x=float(p[field])*int(p['n']);assert abs(x-round(x))<1.e-8
                        return round(x)
                    assert count('planet_period')<=count('planet')
                    trials.append(dict(key=k,mode=mode,**keep(p,'lo hi q m n seed'),detections=count('planet'),
                                   matches=count('planet_period'),signs=count('sign')))
    assert len(seen)==118 and len(meta)==59 and len(ancestry)==177
    assert len(trials)==len({(z['key'],z['mode'],z['q'],z['lo'])for z in trials})==59*36
    assert sum(v['reference']for v in meta)==22
    joint=[]
    # Cells of the paired dynamical model that share exactly the same
    # prior on mass fraction and period as the population grid.
    profiles=load('results/wide_profile_odds.csv')
    parents=load('results/paired_odds.csv')+load('results/extended_odds.csv')
    for t in meta:
        if not t['reference'] or t['group']=='cold':continue
        k=t['key']
        case=k+('-nss'if k in ('v478','j1743')else '')
        A0=float(one(parents,case=case)['BF_A0'])
        for label,law,q0 in [('large','q03to10',.03),('tail','q05to10',.05),('last','q08to10',.08),('full','broad',.001)]:
            z=one(profiles,case=case,nominal=1,p0='100.0',p1='300.0',region=label)
            assert abs(float(z['mass'])-float(t['MB']))<1.e-7 and number(z,'q0','q1')==[q0,.1]
            a,b=number(z,'B0','AB_A')
            assert math.isclose(float(z['mix']),(a+b*A0)/(1.+A0),rel_tol=2.e-8)
            joint.append(dict(key=k,case=case,law=law,prior_A=.5,A0=A0,**keep(z,
                'mass p0 p1 q0 q1 B0 AB_A mix flag B0_method B0_lo B0_hi AB_A_method AB_A_lo AB_A_hi')))
    assert len(joint)==44
    hd=[r for r in load('results/host_continuous.csv') if r['hd']=='206893'
        and float(r['period']) in (277.59,600.)]
    assert len(hd)>=3
    design=[keep(r,'hd system plan sigma period mass total kept min_valid passes right passes14 right14')
            for r in load('results/sum14_blind_power.csv')
            if r['plan']=='three' and r['period']=='277.59' and r['mass']=='0.4']
    assert len(design)==56
    for name,data in [('forecast',design),('hd206893',hd),('double_track',joint),('sample',meta),('responses',trials),('tests',ancestry),('positions',measurements),
                      ('provenance',sorted(inputs.values(),key=lambda x:x['file']))]:
        save(I/(name+'.csv'),data)
    print(len(measurements),'transits of B from the 22 selected systems,',len(trials),'calibrated response rows')
if __name__=='__main__':join()
