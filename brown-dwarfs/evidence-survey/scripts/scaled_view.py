"""Compact, disjoint comparison of the matched orbit with the null.
Read only archived CSV results. Keep the original image reductions here.
"""
from robust_summary import *
from statistics import mean
channels={1:'Gaia',2:'Hip',4:'RV',8:'cA'}
def paths():
    edges=stack('tables/links_??.csv')+stack('tables/scaled_path_*.csv')
    out=[]
    for (hd,rep),g in group(edges,'hd rep').items():
        parts={k:0. for k in channels.values()}
        bits=[];used=0
        for s in g:
            h=int(s['channel'])
            assert int(s['start'])==used and not(h&used)
            used+=h
            assert int(s['end'])==used
            parts[channels[h]]=-float(s['increment'])
            bits.append(channels[h])
        assert used==(15 if hd=='206893' else 7)
        assert abs(sum(parts.values())+float(g[-1]['lnZrel']))<2.e-8
        out.append(dict(hd=hd,rep=rep,source=g[0]['folder'],order=' '.join(bits),ln_BA=sum(parts.values()),
                     **parts,n=g[0]['n'],moves=g[0]['moves'],min_anc=min(floats(g,'ancestors')),
                     max_clone=max(floats(g,'max_error')),max_dll=max(floats(g,'logL_error'))))
    summary('scaled_paths',out)
    return group(out,'hd')
def paired_caps():
    a=stack('tables/caps_*.csv')
    m=[]
    for (k,r),g in group(a,'hd rep').items():
        if len(g)<2:continue
        assert set(t['pole'] for t in g)=={'1','-1'}
        v=dict(hd=k,rep=r,overlap=min(floats(g,'overlap')),ess=min(floats(g,'dyne_ess')),
               err=max(floats(g,'split')),max_weight=max(floats(g,'maxw')))
        for key in ['ln_A0','forward','nested']:
            z=lse(floats(g,key))-log(2.)
            v[key]=z
            if key=='ln_A0':
                v['A0']=exp(z)
                v['P_positive']=exp(next(float(t[key]) for t in g if t['pole']=='1')-log(2.)-z)
        m.append(v)
    summary('scaled_poles',a)
    summary('scaled_paired',m)
    return group(m,'hd')
def main():
    refs={r['id']:r for r in read('results/all_targets.csv')}
    y=stack('tables/scaled_edge_*.csv')
    assert len(y)==84
    summary('scaled_trials',y)
    cases=group(y,'hd side');scores=paths();caps=paired_caps()
    out=[]
    for hd,a in refs.items():
        if (hd,'B') not in cases:continue
        d=dict(hd=hd,name=a['name'],A=a['GaiaA'],Hip=a['HipA'],RV=a['RVA'],
            known='c' if hd=='206893' else 'Ab' if hd=='4113' else '',calibration='initial')
        for side in ['B','A']:
            s=cases[hd,side];z=floats(s,'lnBF')
            assert len(z)==3
            over=min(floats(s,'overlap'));ess=min(floats(s,'ess'))
            k=side+'0'
            if side=='A':k='raw_'+k
            d[k+'_lo']=exp(min(z));d[k+'_hi']=exp(max(z));d['ln_'+k]=median(z)
            d[k]=exp(median(z));d[k+'_ess']=ess;d[k+'_overlap']=over
            d[k+'_flag']=int(ess<200. or over<.06 or max(z)-min(z)>.45 or max(floats(s,'split_error'))>.1)
        s=scores.get((hd,),[])
        d['npath']=len(s)
        if len(s)==6:
            assert len(set(r['order'] for r in s))==6
            v=floats(s,'ln_BA');v0=mean(v)
            d.update(ln_BA=v0,BA=exp(v0),BA_low=exp(min(v)),BA_high=exp(max(v)),
                     min_anc=min(floats(s,'min_anc')),n_moves=s[0]['moves'],n=s[0]['n'],
                     ln_A0=d['ln_B0']-v0,A0=d['B0']*exp(-v0),ln_range=max(v)-min(v),
                     ln_trans_error=max(floats(s,'max_dll')),clone_error=max(floats(s,'max_clone')))
            for k in channels.values():
                d['ln_'+k]=mean(floats(s,k));d['min_'+k]=min(floats(s,k));d['max_'+k]=max(floats(s,k))
            assert abs(v0-sum(d['ln_'+k] for k in channels.values()))<1.e-9
            d['flag_path']=int(d['ln_range']>1.2 or d['min_anc']<12 or d['B0_flag'])
            if hd in ('206893','190406','4747','72946','984','182488'):
                x=next(r for r in read('results/channels.csv') if r['hd']==hd)
                assert abs(v0-float(x['lnBA_mean']))<.00001
        x=caps.get((hd,),[])
        d['caps']=len(x)
        if x:
            v=floats(x,'ln_A0');q=median(v);r=d['ln_B0']-q
            d.update(A0_caps=exp(q),BA_caps=exp(r),ln_BA_caps=r,
                     spread_caps=max(v)-min(v),min_caps=min(floats(x,'overlap')),caps_ess=min(floats(x,'ess')),
                     split_caps=max(floats(x,'err')),nested_caps=median(floats(x,'nested')),
                     forward_caps=median(floats(x,'forward')))
            d['flag_caps']=int(len(v)<2 or max(v)-min(v)>.45 or d['min_caps']<.015
                    or d['caps_ess']<250 or d['split_caps']>.10 or d['B0_flag'])
            if len(s)==6:
                d['closure']=r-d['ln_BA']
                d['consistent']=int(abs(d['closure'])<.65 and not d['flag_caps'] and not d['flag_path'])
        out.append(d)
    assert len(out)==14
    summary('scaled_hosts',out)
if __name__=='__main__':main()
