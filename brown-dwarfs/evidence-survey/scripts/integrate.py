"""Summarize all matched-data and standard model comparisons, with audit trails."""
import sys
from draws import *
from cases import catalog
from omissions import options,summarize as om
BASE=('main','slice','third')
def main():
    summarize(BASE,out='final',minruns=3)
    summarize(('bridge',),out='smc',minruns=1)
    subset=[]
    for k in IDS:
        for j,h in enumerate(HOSTS):
            if 'B' not in h:continue
            m=Model(k)
            for folders in [('main',),('slice',),('third',),('bridge',),BASE]:
                X,M,w,z,Z,E=load(k,j,folders)
                ind=h.index('B')
                a=orbit_values(X,M,h,m.nw,ind)
                for s,lo,hi in [('all',9.99,1000.),('candidate',470.,540.),('published',.95*277.59,1.05*277.59),('short',15.,30.),('year',350.,380.)]:
                    hit=(a['p']>=lo)&(a['p']<=hi)
                    v=w[hit]
                    out=dict(hd=k,model=j,folder='+'.join(folders),window=s,lo=lo,hi=hi,
                              probability=v.sum(),prior=np.log(hi/max(10.,lo))/np.log(100.),ess=ess(v) if len(v) else 0.)
                    if len(v):
                        v=v/v.sum()
                        out.update(apocentre=v@(a['apo'][hit]<=a['limit'][hit]))
                        for what in ['p','m','alpha','K','e','q','i']:
                            for lab,u in zip(['16','50','84'],quant(a[what][hit],v,[.16,.5,.84])):
                                out[what+lab]=u
                    subset.append(out)
    write('windows',subset)
def other():
    for f in sorted(set(x[1] for x in catalog())):
        summarize((f,),out='case_'+f,minruns=1)
    for i in range(len(options())):om(i)
    write('omissions',sum([read('omit%02d'%i) for i in range(len(options()))],[]))
if __name__=='__main__':
    for stage in sys.argv[1:]:{'other':other,'main':main}[stage]()

