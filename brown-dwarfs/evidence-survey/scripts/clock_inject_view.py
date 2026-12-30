"""Tests on the same spectral pixels with paired movements of either sign.
Sums and differences describe an estimator's response to controlled inputs.
"""
from robust_summary import *
sys.path.insert(0,str(D/'spectral'))
import clock_inject as ci
import clock_precision as cg
from clock_inject import cl,np
where='spectral/profiles/clock/pixels/'
def pair(L):
    groups=group(L,'extraction held')
    out=[]
    for (k,h),g in groups.items():
        tags={x['tag']:x for x in g};assert len(g)==len(tags)==25
        a=tags['zero']
        for part in ci.components:
            p=tags['p'+part];b=tags['n'+part]
            r=dict(extraction=k,held=h,experiment=part,**{j:v for j,v in zip(
                ['template','shift','even','odd','width'],ci.components[part])})
            if part=='pair':r.update(shift=float(cl.amps[1]),second=float(cl.amps[2]))
            for col in ('K_one','K_long','K_short','sd_one','sd_long','sd_short','ln_one','ln_two','ln_two_over_one','ln_added','odd_slope'):
                y,v,w=map(float,[a[col],p[col],b[col]])
                r.update({col+'_base':y,col+'_pos':v,col+'_neg':w,col+'_change':.5*(v-w),col+'_bend':.5*(v+w)-y})
            out.append(r)
    return out
def shifts():
    base=group(read('results/cd_clock_runs.csv'),'extraction held slopes label')
    tests=cg.pairs();grid=[];models=[];out=[]
    refined=cg.plan()
    for key,z in sorted(tests.items()):
        tag,k,h=key
        a,b=z[36],z[60]
        stages=2
        if key in refined:
            extra=read(where+'precise_'+'_'.join(key)+'.csv')
            for (n,),g in sorted(group(extra,'jitter_order').items(),key=lambda v:float(v[0][0])):
                assert len(g)==7
                stages+=1
                a,b=b,g
        assert cg.close(a,b),key
        d={x['label']:x for x in a};ref={x['label']:x for x in b}
        y=dict(tag=tag,extraction=k,held=h,order=b[0]['order'],jitter_order=b[0]['jitter_order'],stages=stages)
        for t in ('ln','delta','K1','K2','sd1','sd2','J'):y[t]=max(abs(float(ref[l][t])-float(d[l][t]))for l in ref if ref[l].get(t,''))
        grid.append(y)
        for v in b:
            if tag=='zero':
                c,=base[k,h,v['slopes'],v['label']]
                assert abs(float(c['ln'])-float(v['ln']))<.0002
            models.append(v)
        def delta(r):return float(ref[r]['delta'])
        c=dict(tag=tag,extraction=k,held=h,n=ref['one']['n'],slopes=ref['one']['slopes'],
          ln_one=delta('one'),ln_two=delta('two'),ln_oneF=delta('oneF'),ln_twoF=delta('twoF'),
          ln_two_over_one=delta('two')-delta('one'),ln_added=delta('two')-delta('outer'),
          odd_slope=ref['one']['odd'],even_slope=ref['one']['even'],jitter=ref['one']['J'])
        for dest,col,x in [('one','one','1'),('long','two','1'),('short','two','2')]:
            for fld in ('K','sd','neg'):c[fld+'_'+dest]=float(ref[col][fld+x])
        out.append(c)
    assert len(grid)==200 and len(models)==1400
    summary('cd_clock_injected_order',grid)
    summary('cd_clock_injected_grid',models)
    summary('cd_clock_injected',out)
    changes=pair(out);assert len(changes)==96
    summary('cd_clock_response',changes)
def sense():
    x=stack(where+'curve_*.csv')
    shape=stack(where+'check_*.csv')
    g=stack(where+'seg_*.csv')
    assert len(x)==2200 and len(shape)==100 and len(g)==375
    summary('cd_clock_pixel_checks',shape)
    known=group(x,'tag extraction')
    meta=[]
    for (tag,),q in group(g,'tag').items():
        assert len({r['h']for r in q})==len(q)==15
        assert sum(int(r['pixels'])for r in q)==562376
        meta.append(dict(tag=tag,pixels=sum(floats(q,'pixels')),segments=len(q),
           max_step=max(floats(q,'max_rv_step')),largest_change=max(floats(q,'delta_max')),
           rms_flux=median(floats(q,'delta_rms')),covariance=max(floats(q,'covariance_error'))))
    summary('cd_clock_pixel_masks',meta)
    out=[];response=[]
    for (tag,k),rows in sorted(known.items()):
        assert len(rows)==22
        T=np.array(floats(rows,'bjd'))
        H=cl.template(T);H-=H.mean(0)
        b=H[:,0]/(H[:,0]@H[:,0])
        a=dict(extraction=k,tag=tag)
        for col in ['injected','velocity','change','lin','even','odd','delta_odd','delta_even']:
            y=np.asarray(floats(rows,col))
            if not len(y):continue
            a[col]=b@y
            if y.std()>1.e-7:a['rho_'+col]=np.corrcoef(b,y)[1,0]
        if tag=='zero':
            with np.load(cl.H/f'fit_{k}.npz')as f:
                Q=f['Q'];n=len(f['v'])//len(Q)
                S=np.kron(np.eye(n),b@Q.T)
                K=S@f['v']*1000.;W=S@f['C']@S.T*1.e6
                for j,l in enumerate(['velocity','even','odd'][:n]):
                    assert abs(a[l]-K[j])<.0001
                    a['sd_'+l]=np.sqrt(W[j,j])
                if n==3:a['corr_error']=W[0,2]/np.sqrt(W[0,0]*W[2,2])
        out.append(a)
    for (k,),v in sorted(group(out,'extraction').items()):
        u={r['tag']:r for r in v}
        for key,pars in ci.components.items():
            z=dict(extraction=k,experiment=key)
            for col in ['velocity','odd','even','lin','injected']:
                if col not in u['zero']:continue
                p,m=u['p'+key][col],u['n'+key][col]
                z.update({col+'_at_zero':u['zero'][col],col+'_change':.5*(p-m),col+'_bend':.5*(p+m)-u['zero'][col]})
            response.append(z)
    summary('cd_clock_phase',out)
    summary('cd_clock_phase_response',response)
if __name__=='__main__':sense();shifts()
