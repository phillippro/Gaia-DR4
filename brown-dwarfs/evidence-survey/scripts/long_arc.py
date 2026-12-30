"""Evidence for phenomenological curvature and for additional bodies in K1.
Comparisons across noise families require identical observation vectors.
"""
from robust_summary import *
from scipy.special import logsumexp
import numpy as np
def main():
    x=read('results/wide_fits.csv')
    cards=[];labels={'k1':'Königstuhl 1','m1510':'2M1510','g1048':'GJ 1048'}
    for (n,k),a in group([r for r in x if r['tag'].endswith('8k')],'pair tag').items():
        b={int(r['model']):r for r in a}
        z={i:float(r['logz']) for i,r in b.items()}
        m=b[4];r={'pair':n,'system':labels[n],'tag':k,'z0':z[0],'z2':z[2],'z4':z[4],
            'ln_B0':z[2]-z[0],'ln_binary0':z[4]-z[0],'BF_B0':exp(z[2]-z[0]),'BF_binary0':exp(z[4]-z[0]),
            'span':max(floats(a,'span')),'min_ess':min(floats(a,'miness'))}
        stats=read('wide/view_post_'+n+'_'+k+'.csv')
        for q in ('PB','qB','mB','eB','KB','alphaB','lightG','lightK'):
            t,=[y for y in stats if y['model']=='4' and y['quantity']==q]
            for j in ['05','16','50','84','95']:r[q+j]=float(t['q'+j])
        if n=='k1':
            wise=read('wide/view_wise_'+n+'_'+k+'.csv')
            for model in [2,4]:
                cand=[u for u in wise if u['model']==str(model) and u['parity']=='1' and u['free_pi']=='1' and u['floor']=='15']
                if not cand:continue
                s,=cand
                r['wise_dln_'+str(model)]=float(s['ln_update'])
                r['wise_updated_'+str(model)]=exp(z[model]-z[0]+float(s['ln_update']))
            r['fixed_sample']=int(k in ('full8k','red8k','slow8k','arc8k','curve8k','smooth8k','scan8k'))
        cards.append(r)
    assert len(cards)==16
    summary('long_arc',cards)
    # Combine only compatible data vectors, and make the choice of mixture explicit.
    u={r['tag']:r for r in cards if r['pair']=='k1' and r['fixed_sample']}
    sets={'independent_blocks':['full8k'],'plus_covariance':['full8k','red8k','slow8k','smooth8k'],
          'plus_curvature':['full8k','red8k','slow8k','smooth8k','arc8k','curve8k'],
          'all_matched':list(u)}
    collect=[]
    for name,s in sets.items():
        for w in [0,1]:
            a=[u[b] for b in s]
            vals=[]
            for j in (0,2,4):
                vals.append(logsumexp([r['z'+str(j)]+(r['wise_dln_'+str(j)] if w and j else 0.) for r in a])-np.log(len(a)))
            collect.append(dict(sample=name,wise=w,tags=' '.join(s),log0=vals[0],log_B=vals[1],log_binary=vals[2],
                                BF_B0=exp(vals[1]-vals[0]),BF_binary0=exp(vals[2]-vals[0])))
    summary('long_mixtures',collect)
    a=read('wide/k1/folds_linear.csv');p=stack('wide/k1/pred_*csv')
    if p:
        g=group(p,'tag model fold')
        for (t,j,h),v in g.items():
            if len(v)<2:continue
            if len(g[(t,j,'0')])<2:continue
            def score(q):return logsumexp(floats(q,'logz'))-np.log(len(q))
            full=score(g[(t,j,'0')]);cur=score(v)
            ref,=[r for r in a if r['tag']=='full' and r['fold']==h]
            a.append(dict(tag=t+'_'+j,fold=h,kept=v[0]['nB'],omitted=35-int(v[0]['nB']),logz=cur,held=full-cur,
                          gain=full-cur-float(ref['held']),reps=len(v),miness=min(floats(v,'ess')),span=np.ptp(floats(v,'logz'))))
    summary('k1_blocks',a)
    results=[]
    for (tag,),b in group(a,'tag').items():
        row={int(r['fold']):r for r in b}
        if 0 not in row:continue
        c=dict(model=tag,logz=float(row[0]['logz']),kept=int(row[0]['kept']),positive=None)
        if len(row)==7:
            held=[float(row[i]['gain']) for i in range(1,7)]
            c.update(dict(positive=sum(x>0 for x in held[:4]),gain_sum=sum(held[:4]),gain_min=min(held[:4]),gain_max=max(held[:4]),
                          early=held[4],late=held[5],**{'block%d'%i:v for i,v in enumerate(held[:4],1)}))
        results.append(c)
    summary('k1_prediction',results)
if __name__=='__main__':main()
