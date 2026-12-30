"""Diagnostic separations between selected trajectories at existing calendar
windows. This compares simple predicted means, without refitting the
families. It is not a completeness calculation or a measurement of power.
"""
from host_summary import H,read,table,R,D
import csv,sys,math,itertools,numpy as np
def metric(times,parallax,values):
    # Start with independent measurement errors. Project out arbitrary
    # position, drift, acceleration and a common parallax from a sky track.
    x=(np.array(times)-np.mean(times))/365.25
    q=np.stack([x**k for k in range(3)],axis=1)
    qxy=np.kron(q,np.eye(2))
    qsky=np.column_stack([qxy,np.array(parallax).ravel()])
    sky=np.linalg.qr(qsky,mode='reduced')[0]
    rel=np.linalg.qr(qxy,mode='reduced')[0]
    vel=np.linalg.qr(q[:,:2],mode='reduced')[0]
    def normsq(x,u):
        z=x-(x@u)@u.T
        return np.sum(z*z,axis=-1)
    def x2(name,u):return normsq(values[name].reshape(*values[name].shape[:-2],-1),u)
    a=normsq(values['a'],vel);b=normsq(values['b'],vel)
    t=normsq(values['b'],vel[:,:1])
    raw=x2('relative',rel)
    absolute=x2('absolute',sky)
    summed=x2('sum',sky)
    np.testing.assert_allclose(values['absolute']+values['relative'],values['sum'],rtol=1.e-8,atol=1.e-7)
    return dict(rv_B=np.sqrt(b)/100.,rv_A=np.sqrt(a)/50.,rel=np.sqrt(raw)/100.,
                sum=np.sqrt(summed)/np.hypot(30.,30.),sky=np.sqrt(absolute+raw)/30.,
                joint=np.sqrt((absolute+raw)/30.**2+a/50.**2+b/100.**2),
                B100_offset=np.sqrt(t)/100.)
def build(write=False):
    fits=read(R/'example_spectra.csv')
    controls=[int(r['job'])for r in fits if r['model']in ('0','A')and r['retained']=='1']
    allowed=[r for r in fits if r['model']=='AB'and r['mass']=='1.0' and r['retained']==r['geometry']=='1']
    assert len(controls)==9 and len(allowed)>0
    slots={r['utc']:r for r in read(D/'inputs/sum_windows.csv') if r['hd']=='206893'}
    forecast=read(H/'held_predictions.csv')
    data={(int(r['job']),r['date']):r for r in forecast}
    assert len(forecast)==len(data)==sum(r['retained']=='1'for r in fits)*len(slots)
    assert len(slots)==212
    for v in forecast:
        assert abs(float(v['time'])-float(slots[v['date']]['bmjd']))<1.e-8
    plan=lambda name:[r['utc']for r in read(D/'inputs/sum_extended.csv') if r['hd']=='206893'and r['program']==name]
    m3=plan('mix3');m4=plan('mix4')
    cases=[('one',m3[:6]),('two',m3[:11]),('three',m3),('four',m4)]
    stats=[];details=[]
    for name,dates in cases:
        p=[[float(slots[k][z])for z in ('zero_e','zero_n')]for k in dates]
        times=[float(slots[k]['bmjd'])for k in dates]
        jobs=[int(r['job'])for r in allowed]
        metrics={}
        for code,keys in [('a',['a_rv']),('b',['b_rv']),('sum',['b_e','b_n']),('absolute',['a_e','a_n']),('relative',['rel_e','rel_n'])]:
            def array(group):
                return np.array([[[float(data[j,k][key])for key in keys]for k in dates]for j in group])
            v=array(jobs)[:,None]-array(controls)[None]
            metrics[code]=v[...,0] if len(keys)==1 else v*1000.
        d=metric(times,p,metrics)
        for i,j in enumerate(jobs):
            for h,k in enumerate(controls):
                details.append(dict(calendar=name,n=len(dates),example=j,reference=k,
                               delta=allowed[i]['delta_total'],**{key:float(z[i,h])for key,z in d.items()}))
        for cut in (2.,10.,100.):
            ix=np.array([i for i,r in enumerate(allowed)if float(r['delta_total'])<=cut])
            assert len(ix)>0
            for key,v in d.items():
                q=v[ix];lo=q.min(axis=1)
                i,h=np.unravel_index(q.argmin(),q.shape)
                stats.append(dict(calendar=name,n=len(dates),start=dates[0],end=dates[-1],cut=cut,
                             test=key,N=len(ix),controls=len(controls),minimum=float(lo.min()),
                             median=float(np.median(lo)),maximum=float(lo.max()),example=jobs[ix[i]],reference=controls[h]))
    table('example_dates',details,write)
    table('example_separation',stats,write)
    print(len(slots),'windows',len(allowed),'survivors',len(stats),'forecast summaries')
if __name__=='__main__':build('--write' in sys.argv)
