"""Catalogued estimates of true stellar obliquity and Gaia motion constraints."""
from common import *
from ranks import lorho,test,summarize
from precession import draw_inc
from combine import collect
import sys
def run(key,tag):
    rng=np.random.default_rng(848411);n=30000
    info={r['host']:r for r in build_gaia() if r['was_primary']}
    allr=read(R/'astro_psi_sources.csv')
    r0={r['host']:r for r in allr if int(r['selected'])}
    assert len(r0)==6
    order=list(r0)
    results=[]
    def getpsi(t):
        t={k:float(t['psi_'+k] if k!='i' else t['psi']) for k in ['i','lo','hi']}
        return draw_inc({'p_'+k:v for k,v in t.items()},rng,n,'p')
    # Draw once for each source. Reuse for all alternate catalog comparisons.
    samples=[getpsi(v)for v in allr]
    path=by(R/(tag+'_orbits.csv'))
    common=[]
    for h in order:
        r=info[h]
        chain=np.vstack(collect(h,(key,))[0])
        inner=draw_inc(r,rng,n,'in')
        inc=np.rad2deg(np.arccos(abs(chain[rng.integers(0,len(chain),size=n),2])))
        common.append(amin(inner,inc))
    tilt=np.stack(common,axis=1)
    out=[]
    def score(label,d):
        use=[h for h in order if h in d]
        psi=np.column_stack([samples[allr.index(d[h])] for h in use])
        t=tilt[:,[order.index(h) for h in use]]
        point=test([float(d[h]['psi'])for h in use],[float(path[h]['tilt50'])for h in use])
        vals=summarize(lorho(psi,t))
        r=dict(model=label,n=len(use),central_rho=point['rho'],p_exact=point['p_two_sided'],**vals)
        out.append(r)
        print(label,len(use),*(round(r[k],3) for k in ['central_rho','p_exact','q025','q50','q975']),flush=True)
    score('reference',r0)
    score('single_stars',{h:v for h,v in r0.items() if info[h]['stars']==1})
    score('preferred_only',{h:v for h,v in r0.items() if int(v['preferred'])})
    for alt in allr:
        if int(alt['selected']):continue
        revised=r0.copy();revised[alt['host']]=alt
        score(alt['host']+' '+alt['reference'],revised)
    for name in order:score('omit_'+name,{h:v for h,v in r0.items()if h!=name})
    write(tag+'_psi_checks.csv',out)
    write(tag+'_psi_pairs.csv',[dict(**v,tilt16=path[h]['tilt16'],tilt50=path[h]['tilt50'],tilt84=path[h]['tilt84'],
                                     mass_fraction_below_13=path[h]['frac_mass_below13'],stars=info[h]['stars']) for h,v in r0.items()])
if __name__=='__main__':
    run(*(sys.argv[1:] or ['refined','astro']))
