from test_orbits import *
models=load_models()
k='1515952176488267008'
d=[a for a in read('results/literature_epochs.csv') if a['source_id']==k]
jd,y,s=[np.array([float(a[h]) for a in d]) for h in ('JD','rv_kms','error_kms')]
labels=np.array([a['instrument'] for a in d])
el=models[k]['elements'][2]
rows=[]
summary=[]
for kind,base in [('catalogue',catalogue(k)),('screen',models[k]['elements'][:2])]:
    for i in range(-1,len(jd)):
        ix=np.arange(len(jd))!=i
        rows.append(dict(omit_JD=jd[i] if i!=-1 else 'none',**check(k,kind,jd[ix],y[ix],s[ix],labels[ix],base,el)[0]))
    for extra in [0,0.2,0.5,1.]:
        summary.append(dict(extra_noise_kms=extra,**check(k,kind,jd,y,np.hypot(s,extra),labels,base,el)[0]))
    sub=[a for a in rows if a['baseline']==kind and a['omit_JD']!='none']
    print(kind,len(sub),sum(a['delta_BIC_known_errors']<0 for a in sub),min(a['delta_BIC_known_errors'] for a in sub),max(a['delta_BIC_known_errors'] for a in sub),min(a['K_kms'] for a in sub),max(a['K_kms'] for a in sub))
write('results/gj490_delete.csv',rows)
write('results/gj490_noise.csv',summary)
print('extra noise',[(a['extra_noise_kms'],round(a['delta_BIC_known_errors'],2)) for a in summary])
print('closest to pericenter in cycles',min(abs(((jd-epoch)/el[0]+el[2]+.5)%1-.5)))
v=table('tausb','RVel3')
assert len(v)==6
write('results/v1096_components.csv',v)
