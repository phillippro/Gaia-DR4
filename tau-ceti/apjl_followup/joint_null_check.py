"""Independent angular search close to the joint simulation thresholds."""
import numpy as np
from paths import KFAC,Y,EPOCH,out,save
import joint
from joint_null import N,SEED
from season import SEASONS
from check_tau import search

def run():
    r=joint.labels()['Tau Ceti']
    blocks=joint.prepare(r,0,'visits','base')
    parts=[]
    rng=np.random.default_rng(SEED)
    # Generate the same grouped signs. Build the raw predicted columns here
    # from the time and pointing without using the main orbit projection.
    for d in blocks:
        g=np.floor((d.t+EPOCH-SEASONS)/Y) if d.key=='V' else d.g
        unique,inv=np.unique(g,return_inverse=True)
        signs=(2*rng.integers(0,2,(N,len(unique)))-1)
        X=d.whiten(d.X)
        Q=np.linalg.qr(X)[0]
        W=d.whiten(d.y)
        u=W-X@np.linalg.lstsq(X,W,rcond=None)[0]
        h=(Q**2).sum(axis=1)
        parts.append((d,signs,inv,u,h,X))

    def solve(mode,draw,P):
        data=[];design=[]
        for d,signs,inv,u,h,X in parts:
            y=u
            if mode=='leverage':y=y/np.sqrt(1.-h)
            if mode!='fixed_sky' or d.key=='V':y=y*signs[draw-1,inv]
            phi=2.*np.pi*d.t/P
            c,s=np.cos(phi),np.sin(phi)
            D=np.zeros((d.count,6))
            if d.key=='V':
                D[:,4:]=np.column_stack([c,-s])*KFAC/(P*1000.*r.plx)
            else:
                D[:,:4]=np.column_stack([c[:,None]*d.L,s[:,None]*d.L])
            A=np.column_stack([y,d.whiten(D)])
            Z=A-X@np.linalg.lstsq(X,A,rcond=None)[0]
            data.append(Z[:,0]);design.append(Z[:,1:])
        B=np.vstack(design)
        y=np.concatenate(data)
        return search(B.T@B,B.T@y)

    trial=out('joint_null_trials')
    results=[]
    for d in out('joint_null').itertuples():
        sample=trial[trial['mode']==d.mode]
        score=sample.fixed_feasible if d.test=='K26' else sample.best_feasible
        diff=score-d.threshold
        indices=[diff[diff>0].idxmin(),diff[diff<0].idxmax()]
        if d.unresolved:
            indices.extend(sample.index[sample['possible_'+d.test]&(diff<0)])
        for idx in sorted(set(indices)):
            t=trial.loc[idx]
            P=r.P if d.test=='K26' else t.P
            opt=solve(d.mode,int(t.draw),P)
            assert opt['best']>=score[idx]-1.e-7
            assert opt['best']<=d.threshold+1.e-7 or t['possible_'+d.test]
            row=dict(mode=d.mode,test=d.test,draw=t.draw,P=P,threshold=d.threshold,feasible=score[idx],
                     possible=t['possible_'+d.test],difference=opt['best']-score[idx],**opt)
            results.append(row)
    z=save('joint_null_checks',results,15)
    print('Tests',len(z),'max change',z.difference.max(),'different side of threshold',
          int(((z.feasible>z.threshold)!=(z.best>z.threshold)).sum()))
    print(z[z.draw==8334].to_string(index=False))
if __name__=='__main__':run()
