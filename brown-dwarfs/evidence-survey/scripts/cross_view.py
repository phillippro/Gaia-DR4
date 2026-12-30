"""Score omitted AL 189 B Gaia intervals on their original measurement scale.
Retain the overlap and independent estimates of every predictive density.
"""
from robust_summary import *
def lmean(v):return lse(v)-log(len(v))
def run():
    tests={r['tag']:float(r['logz']) for r in read('al189/cv_validation.csv')}
    laws=group(stack('al189/clock_*_*_[0-9].csv'),'tag law')
    grid={(k[0],k[1]):float(max(g,key=lambda x:int(x['n']))['logz']) for k,g in group(stack('al189/cgrid_*.csv'),'tag law').items()}
    gridded=[]
    for k0,w0 in sorted(grid.items()):
        if k0 not in laws:continue
        z0=lmean(floats(laws[k0],'logz'))
        gridded.append(dict(src=k0[0],law=k0[1],exact=w0,nested=z0,diff=z0-w0))
    if gridded:summary('al_oscillator',gridded)
    ph=group(stack('al189/fit_*_[0-9]_[0-9].csv'),'tag model')
    out=[];time=[];combined=[];off=[]
    tc=stack('al189/cv_scores_*.csv')
    b=group(tc,'train model')
    for prefix,src in [('cv','gaia'),('kc','base')]:
        if not (prefix+'1','4') in b:continue
        for f in range(1,8):
            tag=prefix+str(f)
            m0=tests[src]-tests[tag]
            def pair(id):
                a=b[tag,id]
                assert len(a)>=2
                y=floats(a,'bridge')
                p=lmean(floats(ph[src,id],'logz'));q=lmean(floats(ph[tag,id],'logz'))
                return dict(train=tag,model=id,full=p,training=q,fold=f,n=len(a),nhold=a[0]['nhold'],ln_pred=median(y),
                    nested=p-q,relative=median(y)-m0,train_vs_0=q-tests[tag],minbridge=min(y),maxbridge=max(y),
                    overlap=min(floats(a,'overlap')),ess_forward=min(floats(a,'ess')),direct=median(floats(a,'forward')),
                    error=max(floats(a,'check')),rms=median(floats(a,'rms')),mahal=median(floats(a,'mahal')),
                    P50=median(floats(a,'P50')) if id!='0' else None,p650=median(floats(a,'p650')) if id!='0' else None)
            mod={j:pair(j) for j in ('0','2','4','7')}
            z=mod['4']
            for j,r in mod.items():
                r['type']='orbit'
                r['vs_binary']=r['ln_pred']-z['ln_pred'];out.append(r)
            row=dict(set=src,fold=f,train=tag,hold=z['nhold'],null=m0,nullcheck=mod['0']['ln_pred']-m0,
                     binary=z['ln_pred'],gain=z['relative'],gain_lo=z['minbridge']-m0,gain_hi=z['maxbridge']-m0,
                     q10=mod['2']['relative'],m13=mod['7']['relative'],gap13=z['ln_pred']-mod['7']['ln_pred'],
                     min_overlap=min(r['overlap'] for r in mod.values()),low_ess=min(r['ess_forward'] for r in mod.values()),
                     training=z['train_vs_0'],trainP=z['P50'],trainP650=z['p650'],
                     rms0=mod['0']['rms'],rms=z['rms'],mahal0=mod['0']['mahal'],mahal=z['mahal'])
            for option in (['coherent'] if src=='gaia' else ['coherent','common']):
                c=laws[tag,option];full=laws[src,option]
                assert len(c)>=2 and len(full)>=2
                pN=lmean(floats(full,'logz'));qN=lmean(floats(c,'logz'))
                p=grid.get((src,option),pN);q=grid.get((tag,option),qN)
                out.append(dict(train=tag,model=option,fold=f,n=len(c),nhold=z['nhold'],full=p,training=q,
                      ln_pred=p-q,nested=pN-qN,relative=p-q-m0,train_vs_0=q-tests[tag],type='coherent',vs_binary=p-q-z['ln_pred']))
                row[option]=p-q-m0;row['gap_'+option]=z['ln_pred']-p+q
            time.append(row)
        g=[x for x in time if x['set']==src and x['fold']<=5]
        assert len(g)==5 and sum(int(r['hold']) for r in g)==50
        x=dict(set=src,n=50,blocks=len(g),positive=sum(r['gain']>0 for r in g),min_overlap=min(r['min_overlap'] for r in g))
        for k in ('gain','gain_lo','gain_hi','m13','q10','gap13','coherent','common','gap_coherent','gap_common'):
            if k in g[0]:x[k]=sum(floats(g,k))
        for k in ('rms0','rms'):
            x[k]=sqrt(sum(r[k]**2*int(r['hold']) for r in g)/50.)
        combined.append(x)
    for (tag,j,k),g in group(stack('al189/cv_resid*.csv'),'train model k').items():
        if tag[0:2]+'1' not in {r['train'] for r in out}:continue
        assert len({x['transit'] for x in g})==1
        r=dict(train=tag,model=j,index=k,transit=g[0]['transit'],mjd=g[0]['mjd'],obs=g[0]['obs'])
        mean=sum(floats(g,'pred'))/len(g)
        r.update(pred=mean,sd=sqrt(sum(float(x['sd'])**2+(float(x['pred'])-mean)**2 for x in g)/len(g)),residual=float(r['obs'])-mean)
        off.append(r)
    for name,rows in [('al_predictive',out),('al_missing',time),('al_out_of_sample',combined),('al_residuals',off)]:summary(name,rows)
if __name__=='__main__':run()
