"""Direct, equal-law high-q tests. The null data and noise must match the extraction."""
import sys,csv
import numpy as np
from secondary_summary import entry,load,names,H,write,lm,observables,quantile,logsumexp
from physical_direct import regions
def integrate(case,nr):
    tag,label=case.split('_')
    q0,q1,local=regions[label]
    null={q:entry(tag,names[q[0]],q[1],q[2]) for q in np.ndindex(7,2,2 if tag.startswith('ext') else 3)}
    sat={q:entry(case,names[q[0]],q[1]+2,q[2]) for q in np.ndindex(7,2,nr)}
    rows=[]
    for law in names+['mix']:
        use=[names.index(law)] if law!='mix' else list(range(7))
        for r in list(range(nr))+['mix']:
            a=[ [val[1] for (i,h,j),val in tab.items() if i in use and h==k and (r=='mix' or j==r)]
                for tab in [null,sat] for k in (0,1)]
            assert all(a)
            z=np.array([lm(v) for v in a])
            row=dict(case=case,prior=label,tag=tag,law=law,rep=r,rep_total=nr,Plo=150 if local else 10,Phi=200 if local else 800,
                q0=q0,q1=q1,ln_null=lm(z[:2]),ln_sat=lm(z[2:]),ln_0=z[0],ln_A=z[1],ln_B=z[2],ln_AB=z[3],
                B0=np.exp(z[2]-z[0]),ABA=np.exp(z[3]-z[1]),mixed=np.exp(lm(z[2:])-lm(z[:2])))
            if law=='mix' and r=='mix':
                entries=list(sat.values())
                comp=np.exp([v[1] for v in entries]-logsumexp([v[1] for v in entries]))
                table=[load(t) for t in entries]
                y=np.vstack([u[0] for u in table])
                w=np.concatenate([v[1]*t for v,t in zip(table,comp)])
                assert abs(w.sum()-1.)<1.e-7
                q=y[:,observables.index('frac')]
                assert min(q)>=q0 and max(q)<=q1
                p=y[:,observables.index('Pb')]
                assert min(p)>=row['Plo'] and max(p)<=row['Phi']
                row.update(min_ess=min(t[2] for t in entries),overall_ess=1./(w@w),
                         logz_err=max(t[4] for t in entries),peak_p=w@((p>150)&(p<200)),
                         gt05=w@(y[:,observables.index('ms')]>.5))
                for field in ('Pb','frac','ms','Kb','eb','alphaB','slopeOdd'):
                    v=y[:,observables.index(field)]
                    for suff,val in zip(['05','16','50','84','95'],quantile(v,w)):row[field+suff]=val
                a=[x['mixed'] for x in rows if x['law']=='mix']
                row['min_rep']=min(a);row['max_rep']=max(a)
                row['wide_repeat']=int(max(a)/min(a)>2.)
                print(case,row['mixed'],row['min_rep'],row['max_rep'],flush=True)
            rows.append(row)
    return rows
if __name__=='__main__':
    rows=[]
    for c in sys.argv[1].split(','):rows.extend(integrate(c,int(sys.argv[2])))
    write('mass_test_'+sys.argv[3],rows)

