"""Follow assigned HD 206893 trajectories for a thousand wide revolutions.

Recreate the same draws (including retired cases) used for the two
previously specified period tests. Recompute from osculation, with
the same numerical rule as in the shorter run. Every matched track
and every realization is matched back to the original table.
"""
from assign_orbits import *
def simulate(window,source,rep,chunk,group,cycles,check):
    start=time.time()
    short=100;this=f'{TAG}_{window}_{source}_{short}_{rep}'
    rows=read('tdynamics_'+this)
    assert len(rows)==128
    seed=int(rows[0]['seed'])
    rng=np.random.default_rng(seed)
    m,A,B,T,U,pa,pb,L,q,tests,dx=load_source(window,source,rep,128,rng)
    for k,z in [('P',T[:,8]),('alpha',T[:,10]),('q',q),('mA',T[:,9]),('mB',U[:,9])]:
        assert max(abs(float(t[k])-u) for t,u in zip(rows,z))<1.e-6
    out=[]
    for i in range(chunk*group,(chunk+1)*group):
        t=rows[i]
        y={k:t[k]for k in ('key','case','window','source','rep','trial','seed','P','q','mA','mB','alpha','ecc','ac','ec','aB','eB','relA','relB','geomA','geomB')}
        y.update(plan=cycles)
        for host,X,V in [('A',A,T),('B',B,U)]:
            # At 277.59 or 470-540 days the cap is inactive.
            a=nb.run_one(m,X[i],host,V[i],cycles,checks=16*cycles,cap=160000)
            assert not a['partial_span']
            y.update({host+'_'+k:v for k,v in a.items()})
            y[host+'_3']=t[host+'_short'];y[host+'_100']=t[host+'_status']
            y[host+'_100_time']=t[host+'_wide_cycles']
            if i==0 or check:
                other=nb.run_one(m,X[i],host,V[i],cycles,epsilon=1.e-11,checks=32*cycles,cap=160000)
                y[host+'_fine']=other['status'];y[host+'_fine_error']=other['de']
                y[host+'_fine_time']=other['wide_cycles']
        print(window,source,rep,i,y['A_status'],y['B_status'],time.time()-start,flush=True)
        out.append(y)
    path='swap_trial_' if check else 'swap_long_'
    write(path+this+'_'+str(chunk),out)
if __name__=='__main__':
    windows=sys.argv[3].split(',')
    i=int(os.environ.get('SLURM_ARRAY_TASK_ID',0))
    rest,idx=divmod(i,len(windows));rest,t=divmod(rest,3)
    chunk,rep=divmod(rest,2)
    simulate(windows[idx],['null','A','B'][t],rep,chunk,int(sys.argv[4]),int(sys.argv[5]),task=='test')

