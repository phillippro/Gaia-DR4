"""Check the e limits against fixed nominal null solutions where those are interior."""
from physical import *
d=pd.read_csv('results/physical.csv')
rows=[]
for s in ['field','wide','free']:
 for k in ['hd','gj']:
    if s=='free' and k=='gj': continue
    a=d[(d.target==k)&(d.scan==s)&(d.cap==.88)].iloc[0]
    case=Physical(k,s)
    p0=json.loads(a.z)
    assert abs(case.eval(np.array(p0),True)['chi'].sum()-sum(case.orig[1]['chi'])-a.loss_vs_free)<1.e-4
    cap,old=(.60,.97) if k=='hd' else (.88,.9)
    assert case.orig[0]['els'][1][1]<old
    row=case.run(cap,old,p0)
    row['inner_cap']=old
    print(k,s,round(row['delta_BIC'],2),round(row['e'],2),round(row['e_inner'],2),round(row['tilt'],2),row['success'],flush=True)
    rows.append(row)
    pd.DataFrame(rows).to_csv('results/limits.csv',index=False)
