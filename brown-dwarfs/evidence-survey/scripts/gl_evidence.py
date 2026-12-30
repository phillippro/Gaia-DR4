"""Gl 229. Report sensitivity to the stellar covariance, velocity extraction
and outer mass prior. All ln Z contrasts use identical data on both sides.
No sum over alternative extractions of the same observations.
"""
from inner_summary import *
def star():
    out=[]
    for filename,method in [('stellar_runs','fixed'),('rot_fits','integrated')]:
        raw=stack('tables/'+filename+'.csv')
        for (i,),g in group(raw,'i').items():
            a={r['key']:r for r in g}
            assert len(a)==len(g) and set(a)>=set(('none','c'))
            p,q=a['c'],a['none']
            n=int(p['nruns'])
            r=dict(fit=method,i=i,source=p['extraction'],noise=p['noise'],prior=p.get('prior',''),
                   drop=p['drop'],epoch=p['epoch'],runs=n,ln0=float(q['lnZ']),ln_c=float(p['lnZ']),
                   mb0=float(q['mb50']),mb_c=float(p['mb50']),miness=min(floats(g,'ess')),
                   max_spread=max(floats(g,'spread')))
            for k in ['c','yr','lit']:
                if k not in a:continue
                z=a[k];assert int(z['nruns'])==int(q['nruns'])==n
                offsets=[float(z['z'+str(j)])-float(q['z'+str(j)]) for j in range(n)]
                r['ln_'+k+'_0']=float(z['lnZ'])-float(q['lnZ'])
                r['ln_'+k+'_lo']=min(offsets);r['ln_'+k+'_hi']=max(offsets)
                if k!='c':r['ln_c_'+k]=float(p['lnZ'])-float(z['lnZ'])
            for x in [u+v for u in ['p','m','K','e','i','alpha','rr','rotation','tau','parallax'] for v in ('16','50','84')]:
                r[x]=p.get(x,'')
            for k in ('rot24_35','rot27_31','rot100_140','rotation50','tau50','rr50'):
                r['with_'+k]=p.get(k,'');r['without_'+k]=q.get(k,'')
            r['flag']=int(r['max_spread']>1.)
            out.append(r)
    summary('gl_A_control',out)
    widths=[]
    for key,g in group(stack('gl229/quasi??.csv'),'model').items():
        r=dict(model=key[0],n=len(g),logZ=combine(floats(g,'z')))
        join(r,g,'z P16 P50 P84 tau16 tau50 tau84 frac24_35 frac100_140')
        widths.append(r)
    summary('gl_widths',widths)
def mixes():
    rows=[]
    for k,g in group(read('results/gl_ratio.csv'),'sample kind iteration variant').items():
        a={int(r['mode']):r for r in g}
        for low,label in [(0,'survey'),(5,'LBL + activity'),(7,'LBL + seasonal')]:
            if low not in a or low+1 not in a:continue
            l,u=a[low],a[low+1]
            d=dict(zip('sample kind iteration variant'.split(),k),A=label,baseline=low,
              min_eff=min(float(v['min_wide']) for v in (l,u)),max_weight=max(float(v['max_wide']) for v in (l,u)),
              caution=int(any(int(v['caution']) for v in (l,u))))
            for j,v in enumerate([l,u]):
                for i in [0,1]:d['Z'+str(j+2*i)]=float(v['ln'+str(i)])
            for x,xx in [('A_0',[1,0]),('B_0',[2,0]),('AB_A',[3,1]),('AB_B',[3,2])]:
                d['ln_'+x]=d['Z'+str(xx[0])]-d['Z'+str(xx[1])]
            d['ln_mixed']=lse([d['Z2'],d['Z3']])-lse([d['Z0'],d['Z1']])
            d['BF_mixed']=exp(d['ln_mixed'])
            rows.append(d)
    summary('gl_host_odds',rows)
def wavelengths():
    out=[]
    for sample,path in stages():
        for key,g in group(stack(path+'wl_*.csv'),'kind mode it trial scope dispersion').items():
            common=dict(zip('kind mode it trial scope dispersion'.split(),key),sample=sample)
            q=group(g,'rep')
            pairs=[]
            for (r,),x in q.items():
                a={t['sat']:t for t in x}
                if len(a)<2:continue
                assert len(x)==2
                d=dict(rep=r)
                for k,t in a.items():
                    d['Z'+k]=float(t['ln'])+float(t['baseZ'])
                    d['W'+k]=d['Z'+k]+float(t['delta'])
                d['cost']=d['W1']-d['W0']-(d['Z1']-d['Z0'])
                pairs.append(d)
            if not pairs:continue
            common.update(n=len(pairs),min_ess=min(floats(g,'ess')),min_wide=min(floats(g,'eff_wide')),
                        maxw=max(floats(g,'maxw')),max_wide=max(floats(g,'peak_wide')),quad=max(floats(g,'quad99')))
            for k in ('Z','W'):
                common[k+'_lnB']=lse([r[k+'1'] for r in pairs])-lse([r[k+'0'] for r in pairs])
            common['delta']=common['W_lnB']-common['Z_lnB']
            common['BF']=exp(common['W_lnB'])
            join(common,pairs,'cost')
            common['caution']=int(common['min_ess']<100 or common['min_wide']<50 or common['max_wide']>.10
                    or common['quad']>.01 or len(pairs)<2)
            out.append(common)
    summary('gl_wavelength',out)
if __name__=='__main__':star();mixes();wavelengths()
