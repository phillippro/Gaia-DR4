"""Check the projected positive controls against both sky grids and the original data.

These are offsets and amplitudes on the *same* dataset. Do not convert a
count among these probes into an uncertainty or a physical completeness.
"""
from robust_summary import *
import math
def xy(v):return float(v['east']),float(v['north'])
def stable(rows):
    q=sorted([r for r in rows if float(r['ppm'])>=0.],key=lambda x:float(x['ppm']))
    return next((int(float(r['ppm'])) for j,r in enumerate(q) if all(int(s['near']) for s in q[j:])),None)
def main(partial):
    ref={}
    for r in stack('gravity/astrometry/mixture_*c_standard.csv'):
        if r['prior']=='main' and (r['night'] not in ref or float(ref[r['night']]['ln'])<float(r['ln'])):
            ref[r['night']]=r
    raw=stack('gravity/astrometry/cadd_*.csv')
    assert raw and max(floats(raw,'check'))<.0001 and max(floats(raw,'discrepancy'))<.2
    runs=group(raw,'night offset mesh')
    data=[];mesh=[];rates=[]
    for (n,o,m),g in sorted(runs.items()):
        assert sorted(floats(g,'ppm'))==[-100.,-50.,0.,25.,50.,75.,100.,150.,225.,350.,500.,750.,1000.]
        a,=filter(lambda x:float(x['ppm'])==0.,g)
        v=ref[n]
        err=math.dist(xy(a),xy(v))
        shift=float(a['peak'])-float(v['ln'])
        assert math.isclose(math.dist((float(a['x0']),float(a['y0'])),(float(a['x']),float(a['y']))),
                            4. if int(o) else 0.,abs_tol=1.e-8)
        for r in g:
            d=math.dist(xy(r),(float(r['x']),float(r['y'])))
            assert abs(d-float(r['error']))<1.e-6
            assert int(d<.5)==int(r['near'])
        brief={k:a[k] for k in 'seq night offset mesh control x0 y0 x y distance_fiber signed spread noise check discrepancy elapsed'.split()}
        data.append(dict(brief,standard_delta=err,standard_score=shift,original_error=a['error'],
                 original_gap=a['loss'],original_e=a['east'],original_n=a['north'],stable=stable(g),
                 best=min(floats(g,'error')),refined=sum(map(int,floats(g,'refined'))),
                 margin=min(floats(g,'margin')),miss_highest=int(next(r['near'] for r in g if float(r['ppm'])==1000.)=='0')))
        if m=='0.36' and (n,o,'0.238') in runs:
            a0=sorted(g,key=lambda r:float(r['ppm']))
            b0=sorted(runs[n,o,'0.238'],key=lambda r:float(r['ppm']))
            for i,j in zip(a0,b0):
                assert i['ppm']==j['ppm']
                mesh.append(dict(night=n,offset=o,ppm=i['ppm'],near=i['near'],near2=j['near'],
                      error=i['error'],error2=j['error'],mesh_delta=math.dist(xy(i),xy(j)),
                      gain=float(j['peak'])-float(i['peak']),stable=stable(a0),fine_stable=stable(b0),
                      changed=int(i['near']!=j['near'])))
    nights=sorted({r['night'] for r in data})
    for n in nights:
        atn=[r for r in raw if r['night']==n and r['mesh']=='0.36']
        center=[r for r in atn if r['offset']=='0']
        if not center:
            assert partial
            continue
        for v in sorted(center,key=lambda x:float(x['ppm'])):
            g=[a for a in atn if a['offset']!='0' and a['ppm']==v['ppm']]
            rate=dict(night=n,ppm=v['ppm'],center_error=v['error'],center_near=v['near'],
                    ring_count=len(g),ring_recover=sum(int(s['near']) for s in g))
            join(rate,g,'error loss')
            rates.append(rate)
    if not partial:
        assert len(nights)==6 and min(r['ring_count'] for r in rates)==8
        assert len(mesh)>=6*13
        assert all(sum(1 for r in mesh if r['night']==n and r['offset']=='0')==13 for n in nights)
    summary('c_recovery',rates);summary('c_recovery_tests',data)
    summary('c_recovery_mesh',mesh);summary('c_recovery_grid',raw)
    print('prior',max(floats(data,'standard_delta')),min(floats(data,'standard_score')),max(floats(data,'standard_score')))
    if mesh:print('grid',max(floats(mesh,'mesh_delta')),sum(floats(mesh,'changed')))
    for v in data:
        if v['offset']=='0' and v['mesh']=='0.36':
            r=[q for q in rates if v['night']==q['night']]
            print(v['night'],'0',round(float(v['original_error']),3),'stable',v['stable'],
                  'ring',[(int(float(a['ppm'])),a['ring_recover']) for a in r if float(a['ppm']) in (0,50,100,150,225,350,500,1000)])
if __name__=='__main__':main('--partial' in sys.argv)
