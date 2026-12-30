"""Repeated evidence and physical posterior for the same 22 spectra.
All summaries are conditional on the chosen profile representation.
Only compare absolute normalizations with *identical* profile columns
and profile prior. Integrals average equal prior host/noise masses.
"""
from noise_post import quantile,names
import numpy as np
from scipy.special import logsumexp
from pathlib import Path
import csv,sys
H=Path(__file__).resolve().parent/'profiles'
STORE=H.parent.parent/'outputs'/'cd_profiles'
fields='Pb Kb eb ms alphaB mb ciB Jb slopeEven slopeOdd gpAmp sigma1 sigma2'.split()
def table(cases,reps,laws):
    tab=[]
    for opt in cases:
        for law in laws:
            for rep in reps:
                for j in range(4):
                    key='%s_%s_%d_%d'%(opt,law,j,rep)
                    a,=csv.DictReader(open(H/('orbit_'+key+'.csv')))
                    assert int(a['rep'])==rep and a['case']==opt and int(a['j'])==j and a['law']==law
                    assert float(a['check'])<1.e-5
                    a.update(key=key,j=j,rep=rep,z=float(a['logZ']))
                    tab.append(a)
    return tab
def write(key,data):
    with (H/(key+'.csv')).open('w') as f:
        w=csv.DictWriter(f,list(dict.fromkeys(k for r in data for k in r)))
        w.writeheader();w.writerows(data)
def data(tab):
    block={}
    for q in tab:
        key=q['key']
        with np.load(STORE/(key+'.npz'),allow_pickle=False) as z:
            labels=list(z['fields'])
            assert int(z['seed'])==int(q['seed']) and abs(float(z['logz'])-q['z'])<1.e-7
            y=z['y'][:,[labels.index(n) for n in fields]]
            w=z['w']
        assert np.isfinite(y).all() and abs(w.sum()-1.)<1.e-8
        good=w>1.e-11
        assert w[~good].sum()<1.e-5
        block[key]=(y[good],w[good]/np.sum(w[good]))
    return block
def mix(ss,block,meta,sat):
    q=[r for r in ss if (r['j']>=2)==sat]
    a=np.array([r['z'] for r in q]);a-=logsumexp(a)
    y=np.vstack([block[r['key']][0] for r in q])
    w=np.concatenate([np.exp(v)*block[r['key']][1] for v,r in zip(a,q)])
    assert abs(w.sum()-1.)<1.e-7
    t=dict(**meta,satellite=int(sat),n=len(w),ess=1./(w@w),max_weight=np.max(w))
    for law in sorted(set(r['law'] for r in ss)):
        t['w_'+law]=sum(np.exp(v) for v,r in zip(a,q) if r['law']==law)
    for k in ('Jb','slopeEven','slopeOdd','sigma1','sigma2'):
        for u,v in zip(['05','16','50','84','95'],quantile(y[:,fields.index(k)],w)):t[k+u]=v
    if sat:
        p=y[:,0];m=y[:,3];k=y[:,1]
        if meta['case'].startswith('mock'):
            tag=meta['case'][4:]
            pred=59.7 if tag in ('off','small') else 14.68 if tag=='fast' else 169.4
            t.update(p_input=pred,match10=w@(abs(p/pred-1.)<.10),match5=w@(abs(p/pred-1.)<.05))
        t.update(peak=w@((p>150.)&(p<200.)),near=w@(abs(p-171.11)<5.),alias=w@((p>104.)&(p<123.)),
               massive=w@(m>.5),above100=w@(k>100.))
        for u,g in [('',w),('window_',w*((p>150.)&(p<200.)))]:
            if g.sum()<1.e-6:continue
            g=g/g.sum()
            for key in ('Pb','Kb','ms','alphaB','eb','mb'):
                for label,var in zip(['05','16','50','84','95'],quantile(y[:,fields.index(key)],g)):t[u+key+label]=var
    return t
def calc(ss,block,meta,pst):
    # The count is the number of independent repeats *and* laws.
    logZ=[];count=len(ss)//4
    for j in range(4):
        a=[r['z'] for r in ss if r['j']==j];assert len(a)==count
        logZ.append(logsumexp(a)-np.log(count))
    h=np.array(logZ)
    t=dict(**meta,live_min=min(int(r['live']) for r in ss),N=len(ss),min_ess=min(float(r['ess']) for r in ss),
         worst_check=max(float(r['check']) for r in ss),max_err=max(float(r['error']) for r in ss))
    for lab,z in zip(('0','A','B','AB'),h):t['lnZ_'+lab]=z
    null=logsumexp(h[:2])-np.log(2.);sat=logsumexp(h[2:])-np.log(2.)
    t.update(ln_null=null,ln_sat=sat,ln_sum=logsumexp(h)-np.log(4.))
    for label,bf in [('A0',h[1]-h[0]),('B0',h[2]-h[0]),('BA',h[2]-h[1]),('ABA',h[3]-h[1]),
                     ('ABB',h[3]-h[2]),('mixed',sat-null)]:
        t['ln_'+label]=bf;t[label]=np.exp(bf)
    for label in ('peak170','near','alias'):
        sel=[r for r in ss if r['j']>=2]
        L=np.array([r['z'] for r in sel])
        t[label]=np.exp(L-logsumexp(L))@np.array([float(r[label]) for r in sel])
    if meta['rep']=='mix':
        for b in (False,True):
            pp=mix(ss,block,meta,b);pst.append(pp)
            if b:assert abs(t['peak170']-pp['peak'])<1.e-5
    return t
def run(cases,n,laws,tag):
    odds=[];pst=[]
    for opt in cases:
        tab=table([opt],range(n),laws);block=data(tab)
        for law in laws+['mix']:
            x=[r for r in tab if law=='mix' or r['law']==law]
            for rep in list(range(n))+['mix']:
                ss=[r for r in x if rep=='mix' or r['rep']==rep]
                meta=dict(case=opt,profile=ss[0]['profile'],even=ss[0]['even'],odd=ss[0]['odd'],law=law,rep=rep)
                r=calc(ss,block,meta,pst);odds.append(r)
                if law=='mix':
                    print(opt,rep,*(round(r[z],4) for z in ('B0','ABA','mixed','peak170','alias','ln_sum')),flush=True)
        del block
    write('odds_'+tag,odds);write('posterior_'+tag,pst)
if __name__=='__main__':run(sys.argv[1].split(','),int(sys.argv[2]),names if sys.argv[3]=='all' else sys.argv[3].split(','),sys.argv[4])
