"""Two-tolerance checks for the selected configurations. No sampler."""
import sys,math,collections
from host_summary import H,read,load,eq,num,table,get,R
def build(write=False):
    refs=read(R/'example_spectra.csv')
    best=[int(r['job'])for r in refs if r['model']=='AB' and r['retained']==r['geometry']=='1'
           and float(r['delta_total'])<=2. and r['mass']=='1.0']
    assert len(best)==10
    g=collections.defaultdict(dict)
    for r in load('span_[0-9]*',22):
        j=int(r['job']);it=int(r['task'])
        assert j==([0]+best)[it%11]
        assert num(r,'planned_yr')==100000. or abs(num(r,'planned_yr')-100000.)<1.e-6
        assert num(r,'de')<1.e-6 and r['version']=='4.4.10'
        assert num(r,'epsilon')==(1.e-9,1.e-11)[it//11]
        if r['status']=='retained':
            eq(r['integrated_yr'],100000.,1.e-9)
            assert r['visits']=='100001'
        assert it//11 not in g[j];g[j][it//11]=r
    out=[]
    for j in [0]+best:
        a=g[j][0];b=g[j][1];ref,=[r for r in refs if int(r['job'])==j]
        safe=int(a['status']==b['status']=='retained')
        d=min(num(v,'min_peri')for v in [a,b])
        out.append(dict(job=j,eB=ref['ecc'],sign=ref['sign'],delta=ref['delta_total'],
                     status=a['status'],event=a['event'],years=a['integrated_yr'],tight=b['status'],
                     tight_event=b['event'],tight_yr=b['integrated_yr'],retained=safe,
                     min_peri=d,clear_001=int(safe and d>=.01),
                     max_change=max(num(v,'max_change')for v in [a,b]),max_energy=max(num(v,'de')for v in [a,b])))
    table('example_span',out,write)
    raw,replica=[read(H/(q+'_49.csv'))[0]for q in ('example','replica')]
    assert {k:v for k,v in raw.items() if k!='exec_s'}=={k:v for k,v in replica.items() if k!='exec_s'}
    print('100,000 years, two tolerances',len(out),'including baseline',
          sum(t['retained']for t in out),'retained',sum(t['clear_001']for t in out),'also clear 0.01 au')
if __name__=='__main__':build('--write'in sys.argv)
