"""A fixed mass and period scale, plus a photocentre stress test.
The measured positions of HD 206893 B do not enter this experiment.
"""
from positions import *
from population import posterior
from inject import simulate,summarize

def run():
    out=[]; trials=[]
    for k in sorted(META):
        a=Track(k)
        for j in range(4):
            seed=zlib.crc32(('orbital'+k).encode())%100000000+j
            p=13 if k in ('g210','j0719','j1743','lhs') else 11
            x=qmc.Sobol(7,scramble=True,seed=seed).random_base2(p)
            for mode in ('ecc','circ','flux'):
                if mode=='flux':
                    low=100.
                    b=a.motion(x)
                    fractions={'half_light_effect':.025*2.**x[:,6]}
                else:
                    low=277.59
                    v=x.copy()
                    if mode=='circ':v[:,2]=0.
                    b=a.motion(v,low,low)
                    fractions={'analog' if mode=='ecc' else 'analog_circ':.4/a.mb}
                for tag,val in a.ratios(b,fractions):
                    row=moments(k,'nominal',j,low,tag,val)
                    if mode!='flux':row['high']=low
                    out.append(row)
        trials.extend(simulate(k,4096,1,benchmark=True))
        print(k,len(out),flush=True)
    save(O/'benchmark_draws.csv',out)
    save(O/'benchmark_injections.csv',trials)
    save(O/'benchmark_limits.csv',summarize(trials))
    return out

def report(out):
    results=[]
    for law in ('analog','analog_circ','half_light_effect'):
        mat=[];warnings=[]
        for k in sorted(META):
            v=sorted([r for r in out if r['key']==k and r['law']==law],key=lambda r:int(r['rep']))
            assert len(v)==4
            row=np.array([float(r['BF']) for r in v])
            mat.append(row)
            wg=row/row.sum()
            mx=max(w*float(r['max_weight'])for w,r in zip(wg,v))
            ess=1./sum(w*w/float(r['ess'])for w,r in zip(wg,v))
            if mx>.05 or ess<100 or max(row)/min(row)>1.5:warnings.append(k)
        mat=np.array(mat)
        vals=[posterior(x)['upper95']for x in mat.T]
        results.append(dict(law=law,flags=len(warnings),flagged=' '.join(warnings),
                    **posterior(mat.mean(axis=1)),low_rep=min(vals),high_rep=max(vals)))
    save(O/'benchmark.csv',results)
    for v in results:print(v['law'],v['upper95'],v['L100'],v['flagged'])
if __name__=='__main__':report(run())
