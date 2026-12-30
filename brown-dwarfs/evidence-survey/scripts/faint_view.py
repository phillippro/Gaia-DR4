"""Compare DR4 line shifts in selected control stars, one spectrum at a time.

The velocity solutions and spectra reuse observations, and never
enter the same likelihood. The template-averaged diagnostic assigns
equal prior mass to three templates, with each template shared across
all visits of one source. A clock supplied by the catalogue is fixed.
"""
from ground_view import *
from math import log
from scipy.special import logsumexp
import sys
F=S/'cold/rvs_control'
H=F/'reference'
def f(d,k):return np.array([float(x[k])for x in d])
def eq(x,y,b=1.e-6):assert abs(x-y)<b,(x,y,b)
def inputdata():
    rows=[];ps=[];byid={r['source_id']:r for r in rd(S/'results/rvs_flags.csv')}
    cfg=H/'curves'
    sel=[]
    for bit in [0,1]:
        red=rd(H/'Red.csv')
        ids=[j for j,r in enumerate(red)if int(byid[r['source_id']]['bit'])==bit and r['ipd_frac_multi_peak']=='0']
        sel+=[f'R{j}'for j in sorted(ids,key=lambda j:-n(red[j],'semi_major_axis')*n(red[j],'rv_expected_sig_to_noise'))[:8]]
    sel+=['R0']+['F'+str(j) for j in range(16)]
    for g in sorted(cfg.glob('*.csv')):
        t=rd(g)[0];k=t['key'];p=H/t['file'];z=g.with_suffix('.npz')
        assert k==g.stem and sha256(p.read_bytes()).hexdigest()==t['sha256'] and sha256(z.read_bytes()).hexdigest()==t['reduced']
        r=byid[t['source_id']]
        assert r['bit']==t['bit']and k in r['code_list'].split()
        v=rd(H/f'spectra_{k}.csv')
        assert len(v)==int(t['matched'])and len(set(x['tid']for x in v))==len(v)
        assert int(t['nRV'])<=int(t['valid']) and int(t['epochs'])>=int(t['clean'])>=len(v)
        with np.load(z)as h:
            assert np.array_equal(h['tid'],np.array([int(x['tid'])for x in v]))
            assert h['quantized'].shape==(3,2,len(v),169)
            for x,j in [('day','day'),('al','al'),('model','model'),('unc','sigma')]:
                assert max(abs(h[x]-f(v,j)))<1.e-6
        rows.append(t);ps+=v
    unique(rows,'source_id');unique(rows,'key')
    assert set(x['key']for x in rows)==set(sel) and len(rows)==33
    for k,v in dict(calc=1.e-6,spec_delta=15.,rel=.018,dt=110.,pack=.01).items():check(rows,k,v)
    output('red_inputs',rows);output('red_transits',ps)
    return {x['key']:x for x in rows}
def read(tag,size,inputs):
    files=sorted((F/tag).glob('fit_*.csv'))
    assert len(files)==size,(tag,len(files))
    results=[]
    for p in files:
        d=rd(p);a=d[0];code=a['key'];q=inputs[code]
        assert a['source_id']==q['source_id'] and a['bit']==q['bit']and int(a['obs'])==int(q['matched'])
        assert all(t['key']==code and t['tag']==tag and t['rep']==a['rep'] for t in d)
        check(d,'calc',1.e-6)
        unique(d,'method sky alpha template')
        for lab,g in grouped(d,'method sky alpha'):
            assert len(g)==4
            h=[r for r in g if r['template']!='mean']
            m=next(r for r in g if r['template']=='mean')
            eq(logsumexp(f(h,'ln'))-log(3.),n(m,'ln'))
        results+=d
    return results
def mix(d):
    out=[]
    for lab,q in grouped(d,'key source_id bit method sky template'):
        m=lab['method'];rows=by(q,'alpha')
        z={};f0=None
        for k in ['-0.146','0.0','0.146']:
            t=sorted(rows[k,],key=lambda r:int(r['rep']))
            if f0 is None:f0=t
            z[k]=f(t,'ln')
        a,b,c=z.values()
        k=q[0]['key'];v=next(r for r in q if r['alpha']=='0.0')
        L=lambda t:logsumexp(t)-log(len(t))
        out.append(dict(**lab,group=k[0],runs=len(a),tag=v['tag'],n=v['obs'],valid=v['valid'],K=v['K'],snr=v['snr'],
                null=L(b),plus=L(c)-L(b),minus=L(a)-L(b),contrast=L(c)-L(a),dominant=v['winner'],
                prior=v['template_peak'],noise=np.std(c-b,ddof=1)/np.sqrt(len(b))if len(b)>1 else 0.,
                change=np.ptp(c-b),min_ess=min(f(q,'ess')),max_weight=max(f(q,'top')),edge=max(f(q,'boundary'))))
    return out
def pool(d):
    ret=[]
    for lab,g in grouped(d,'group bit method sky template'):
        unique(g,'source_id')
        def calc(h):
            a=f(g,h);s=sum(a)
            return {h:s,h+'_min_drop':s-max(a),h+'_max_drop':s-min(a),
                h+'_pos':sum(a>0.),h+'_med':np.median(a),h+'_max':max(a),h+'_min':min(a)}
        r=dict(**lab,stars=len(g),obs=int(sum(f(g,'n'))),valid=int(sum(f(g,'valid'))),err=np.linalg.norm(f(g,'noise')),
            worst=max(f(g,'change')),peak=max(f(g,'max_weight')),edge=max(f(g,'edge')),best=g[np.argmax(f(g,'plus'))]['key'],
            **calc('plus'),**calc('minus'),**calc('contrast'))
        ret.append(r)
    return ret
def main(noise=True):
    inputs=inputdata()
    ref=read('redMain',33,inputs);dense=read('redFine',33,inputs)
    if noise:hard=read('redNoise',68,inputs)
    trials=[]
    z=by(ref,'key method sky template alpha')
    w=by(dense,'key method sky template alpha')
    for label,g in z.items():
        if label not in w:continue
        a=g[0];b=w[label][0]
        assert a['div']=='4'and b['div']=='8'
        h=dict(key=a['key'],template=a['template'],method=a['method'],alpha=a['alpha'],sky=a['sky'],
               gamma=n(b,'ln')-n(a,'ln'))
        if a['method']=='range2':
            y=w[a['key'],'range',a['sky'],a['template'],a['alpha']][0]
            h['amp']=n(b,'ln')-n(y,'ln')
        trials.append(h)
    unique(trials,'key method sky template alpha')
    output('red_integration',trials)
    stars=mix(ref);output('red_response',stars)
    output('red_response_groups',pool(stars))
    opt=[t for t in dense if t['template']=='mean']
    output('red_slope_grid',opt)
    if noise:
        m=mix(hard)
        assert all(q['runs']==4 for q in m)
        match=by(stars,'key method sky template')
        for q in m:
            r=match[tuple(q[c]for c in 'key method sky template'.split())][0]
            q.update(fast_plus=n(r,'plus'),fast_minus=n(r,'minus'),diff=q['plus']-n(r,'plus'))
        output('red_repeat',m);output('red_repeat_groups',pool(m))
if __name__=='__main__':main('--part'not in sys.argv)
