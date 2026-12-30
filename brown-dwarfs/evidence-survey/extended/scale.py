"""Test the physical amplitude scale of periodic features, including the
catalogue circular periods and the best period found by the blind test."""
from inject import *
import physical as ph
def test(k):
    out=[]
    sd={x['source_id']:x for x in read(HERE/'data'/'spurious.csv')}
    for m in ['shared','solo','angle']+(['raw'] if k in study.COND else []):
        a=geo.Dual(k,m)
        _,p=a.scan(a.y[None])
        for j,suffix in enumerate(('a_id','b_id')):
            v=sd[ll.SYSTEMS[k][suffix]]
            z={'max':p[0,j]}
            if m=='raw' and j==0:z['nss']=float(study.COND[k]['period'])
            f=float(v['astro_circ_freq'] or 0.)
            if f>0:
                z['catalog']=1./f
                if v['astro_circ_scanangle_freq_offset']:
                    z['catalog_angle']=1./(f+float(v['astro_circ_scanangle_freq_offset']))
            for name,t in z.items():
                if not (geo.P0<=t<=geo.P1 or name=='nss'):continue
                d=ph.diagnose(a,j,t,name)
                d.update(jitter=a.meta['j'+'AB'[j]],n=a.meta['n'+'AB'[j]],delta_maximum=d['delta']-d['maximum_gain'])
                out.append(d)
    return out
if __name__=='__main__':
    target=sys.argv[1] if len(sys.argv)>1 else 'all'
    g=geo.KEYS if target=='all' else target.split(',')
    if target=='all':g=[g[int(os.environ['SLURM_ARRAY_TASK_ID'])]]
    geo.R.mkdir(exist_ok=True)
    for k in g:
        v=test(k)
        ll.write(geo.R/('limits_'+k+'.csv'),v)
        for r in v:
            if r['body']=='B' and r['setting']!='raw':print(k,r['setting'],r['source'],
                *(round(r[q],5) for q in ['period','delta','alpha','q_circular','q_lower_gain','maximum_alpha','maximum_gain']))
