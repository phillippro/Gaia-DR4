import csv,collections
rows=list(csv.DictReader(open('Gaia_DR4_trends.csv')))
assert len(rows)==len(set(t['source_id'] for t in rows))==25692
def z(t,k):
 return abs(float(t[k])/float(t[k+'_error'])) if t[k] and float(t[k+'_error'] or 0)>0 else 0
out=[]
for t in rows:
 if t['ast_model']!='JerkColour':continue
 a,j=[max(z(t,p+'ra'),z(t,p+'dec')) for p in ['acceleration_','derivative_acceleration_']]
 v,w=[z(t,p+'_derivative_velocity') for p in ['first','second']]
 t.update(max_ast_acc_z=a,max_ast_jerk_z=j,rv_slope_z=v,rv_curvature_z=w,both_acc_3=int(min(a,v)>=3),both_acc_5=int(min(a,v)>=5),both_acc_jerk_3=int(min(a,v,j,w)>=3))
 out.append(t)
for s in [out,[t for t in out if t['rv_model']=='TrendSB1']]:
 print(len(s),[sum(t[k] for t in s) for k in ['both_acc_3','both_acc_5','both_acc_jerk_3']],collections.Counter(t['subtype'] for t in s))
with open('Gaia_DR4_acceleration_matches.csv','w') as f:
 w=csv.DictWriter(f,fieldnames=out[0]);w.writeheader();w.writerows(out)
