"""Influential systems, Sun-like stars and compact-planet sensitivity checks."""
from rates import *
def main():
    w=pd.read_csv('results/windows.csv',dtype={'name':str}).set_index('name')
    d=read('response.csv.gz').query('arm=="HGR" and case=="exact"').copy()
    records=[]
    for name in d.loc[d.y3>.01,'name']:
        records.extend(run(d[d.name!=name],"drop_"+name,order=17))
    sun=w.index[(w.M>=.9)&(w.M<=1.1)]
    records.extend(run(d[d.name.isin(sun)],"Sun_like",order=17))
    e=read('small_equal_response.csv.gz').query('arm=="HGR" and case=="compact"').copy()
    # Hard minimum-mass labels are a stress test only. Keep true-mass injections.
    for j in range(4):e['se'+str(j)]=e['min'+str(j)]
    records.extend(run(e,'hard_labels','se',order=17))
    records.extend(run(e[e.name.isin(sun)],'hard_labels_Sun_like','se',order=17))
    df=pd.DataFrame(records)
    df.to_csv(root/'sensitivity.csv',index=False)
    print(df[['case','N','prior','R025','R50','R975','p50','q50','gap50','Pr_plus']].round(4))
    # Probability of seeing zero correctly matched pairs if b=0.04, q=0.20.
    p=e.c33.to_numpy()/180
    pd.DataFrame([dict(b=.04,q=.2,R=r,mean=p.sum()*.04*.2*r,
                       Pr_zero=np.prod(1-p*.04*.2*r)) for r in [.5,1,2,3,5]]).to_csv(root/'zero.csv',index=False)
if __name__=='__main__':main()
