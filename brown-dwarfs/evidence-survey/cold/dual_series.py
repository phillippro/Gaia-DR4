"""Where can a short orbit hide when we add earlier absolute positions?

Compare hypotheses using the same angular states, stellar calibrations,
orientations, masses and accepted stability screen on both sides. The K
branch is a conditional sensitivity test restricted to two ordinary
stellar components. Its normalization is carried through in the null.
"""
from plate_joint import Single,Double,agree,Marginal,peak
from plate_signal import aggregate,add,Joint,Map,prepare
from paired_signal import Pair,params,draw,copy,vector,WIN,save,Y
from rotation_restrict import design
from variable_arc import empirical
from host_adaptive import Search
from mass_light import coordinates,conditioned,source
from collections import defaultdict
from scipy.special import logsumexp
from scipy.stats import qmc
import os,sys,zlib
import numpy as np
def terms(key,a,d,p):
    z,valid,order=coordinates(key,d['mass']*(a.plx/p)**3,d['frac'],p,a.L)
    # Treat out-of-domain states as absent in the conditional branch.
    # A finite sentinel permits tabulation on common support even
    # where all terms within a cell have effectively zero weight.
    return {k:np.maximum(-1.e6,conditioned(z,valid,order,s,False))for k,s in [('K',.10),('broadK',.30)]}
def extend(values,label,mode,t,y0,y):
    add(values[mode],t)
    if mode==label:
        for key in y0:
            add(values[key],{k:v+(y0 if k in ('null','B')else y)[key]for k,v in t.items()})
def track(tag,lab,variables,scores,group):
    # Report both individual draw and *outer state* weight concentration.
    # Each outer state can recur in every scrambled Sobol block.
    var={k:np.concatenate(b) for k,b in variables.items()}
    ok=var['pass5'];adj=var['adjust'];m=lab['N']
    rec=[];top=[]
    if ok.any():
        for v,t in scores.items():
            for k,z in t.items():
                if lab['matched'] and k=='both':continue
                w=np.where(ok,np.concatenate(z)+adj,-np.inf)
                if np.max(w)<-1.e5:raise ValueError((lab,'empty',v,k))
                s=w-logsumexp(w)
                b=np.exp(s)
                a=b.reshape(-1,m).sum(0)
                d=defaultdict(float)
                for i,h in zip(group,a):d[i]+=h
                u=np.array(list(d.values()))
                row=dict(**lab,mode=v,model=k,groups=len(d),ess=1./(b@b),big=b.max(),
                    state=1./(a@a),state_top=a.max(),original=1./(u@u),original_top=u.max())
                for lo,hi in [(.5,35.),(35.,70.),(70.,100.),(100.,150.),(150.,175.),(175.,200.),(200.,235.),(235.,300.)]:
                    row['p'+str(int(hi))]=b@((var['pA']>=lo)&(var['pA']<hi))
                rec.append(row)
                for i in np.argpartition(b,-3)[-3:]:
                    top.append(dict(**lab,mode=v,model=k,index=i,group=group[i%m],weight=b[i],
                        pA=var['pA'][i],pB=var['period'][i],planet=var['planet'][i],m=var['m'][i]))
    root=WIN/tag;root.mkdir(exist_ok=True)
    for name,rows in [('support',rec),('peak',top)]:
        if rows:save(root/(name+'_'+'_'.join(str(lab[k])for k in ('key','kind','vis','component','primary','matched','rep'))+'.csv'),rows)
    ans=aggregate(tag,lab,variables,scores)
    for r in ans:
        if r['guard']==5.:
            print(tag,lab['kind'],lab['primary'],lab['component'],lab['matched'],r['method'],
                  round(r['A']-r['null'],5),round(r['B']-r['null'],5),round(r['A_ess'],2),round(r['B_ess'],2),flush=True)
def single(tag,key,form,kind,vis,primary,match,rep,lev,rpt,modes):
    power=lev;N=1<<power
    seed=zlib.crc32(f'duo_{tag}_{key}_{form}_{kind}_{vis}_{primary}_{match}_{rep}'.encode())
    code='h'+key[1:]
    law='high';src=source(form)
    guided=key=='w23'and primary==1
    train=0;pilot=0
    if guided:
        g,basis=prepare(tag,code,form,src,rep,power,rpt,kind,vis,law,match)
        model=Map(vis,kind,.40)
        seed=basis.get('seed',seed)
    elif key=='w30'and primary==2:
        obj=Search(tag,src,form,rep,power,match,primary)
        g=obj.g;seed=obj.seed
        train=4;pilot=max(2,min(4,rpt-1))
        obj.train(train,pilot)
    else:g=Joint(src,code,form,rep,seed,N,'standard',50.)
    if not train:
        U=qmc.Sobol(15,seed=seed).random_base2(power+rpt).reshape(-1,N,15)
    else:U=obj.samples(rpt,'science')
    a=params(g.a,g.A.d,g.A.d['mass'],primary)
    ca=g.A.r0
    tests={m:Single(key,a,g.B,m)for m in modes}
    L={k:v.solve(ca,test=True)for k,v in tests.items()}
    y0=terms(key,g.a,g.A.d,ca[:,4])
    choices=['Gaia']+modes+list(y0)
    vals=defaultdict(list);ll={k:defaultdict(list)for k in choices}
    weights=[]
    for j,z in enumerate(U):
        if train:
            u,x,adjust,corr=obj.cube(z,.28)
            weights.append(np.mean(np.exp(corr)))
        else:
            g.rng.shuffle(z)
            if guided:u,adjust,_=model.sample(g,z,law,match)
            else:u=z[:,:14];adjust=np.zeros(N)
            weights.append(np.mean(np.exp(adjust)))
        q,v,r0,r,ok,guard=g.solve(u,law,primary,match)
        if train:ok&=(obj.width>0.)
        add(vals,dict(m=q['m'],period=q['period'],planet=q['planet'],pA=q['pA'],guard=guard,pass5=ok,adjust=adjust))
        add(ll['Gaia'],{k:l+(r0 if k in ('null','B')else r)for k,l in v.items()if k!='both'or not match})
        y=terms(key,g.a,g.A.d,g.last_xa[:,4])
        gain=q['common']
        for name,m in tests.items():
            t=dict(null=L[name]+r0,A=m.solve(g.last_xa,g.last_apar,test=(j==0))+gain+r,
                B=m.solve(ca,sb=g.last_par,test=(j==0))+r0)
            if not match:t['both']=m.solve(g.last_xa,g.last_apar,g.last_par,test=(j==0))+gain+r
            extend(ll,modes[0],name,t,y0,y)
    lab=dict(tag=tag,key=key,kind=form if key=='w30'else kind,vis=vis,law=law,matched=match,component=0,primary=primary,
        rep=rep,seed=seed,N=N,repeat=1<<rpt,guided=int(guided or bool(train)),nrv=g.rv.n,error=max(m.err for m in tests.values()),
        mirror=g.equal,check=g.error,axis=g.checkshort,normalization=np.mean(weights),training=train,pilot=pilot)
    track(tag,lab,vals,ll,g.A.d['orig'])
def double(tag,component,primary,match,rep,level,rpt,modes):
    N=1<<level;key='w33';law='high'
    seed=zlib.crc32(f'duo_{tag}_{component}_{primary}_{match}_{rep}'.encode())
    arc=empirical('a1','leave',1.)[0]
    g=Pair(rep,N,primary=arc,src='vrState')
    A=Marginal(arc,g.da,g.x);B=Marginal(g.b,g.db,g.y)
    va=A.var+.15**2;vb=B.var+.15**2
    joint=lambda a,b:(vb*a[:,4]+va*b[:,4])/(va+vb)
    p=joint(A.cal,B.cal)
    a=params(arc,g.da,g.da['mass']*(arc.plx/p)**3,primary)
    b=params(g.b,g.db,g.db['mass']*(g.b.plx/p)**3,component)
    mult=-b['beta']/a['beta']
    scale=(a['host']/b['host'])**(2./3.)*abs(mult)
    cap=np.minimum.reduce([np.full(N,13.),13./scale,.5*b['host'],.5*a['host']/scale])
    hi=np.clip(np.log(cap)/np.log(13.),0.,1.)
    tests={k:Double(a,b,A,B,k)for k in modes}
    ref={k:t.solve(A.cal,B.cal,test=True)for k,t in tests.items()}
    y0=terms(key,arc,g.da,p)
    vals=defaultdict(list);ll={k:defaultdict(list)for k in ['Gaia']+modes+list(y0)}
    rng=np.random.default_rng(seed+19);dim=9 if match else 14
    U=qmc.Sobol(dim,seed=seed).random_base2(level+rpt).reshape(-1,N,dim)
    equality=0.;weights=[]
    for j,z in enumerate(U):
        rng.shuffle(z)
        if match:
            u,density=design(z,hi)
            v=draw(b,u,p,law);s=copy(b,a,u,p,v,mult)
            equality=max(equality,peak(v['par'][:,3:]*b['beta']+s['par'][:,3:]*a['beta']),peak(v['mp']*scale-s['mp']))
            ok=(density>0.)&(s['mp']>=1.)&(s['mp']<=13.)
            assert equality<1.e-7
        else:
            density=np.ones(N)
            v=draw(b,z,p,law);s=draw(a,z[:,7:],p,law)
            ok=(v['mp']<=13.)&(s['mp']<=13.)
        guard=np.minimum(s['guard'],v['guard'])
        weights.append(np.mean(density))
        add(vals,dict(m=v['mp'],period=v['par'][:,0]*Y,planet=s['mp'],pA=s['par'][:,0]*Y,
            guard=guard,pass5=ok&(guard>=5.),adjust=np.log(np.maximum(1.e-100,density))))
        ca,ga=A.shift(vector(a,s),j==0);cb,gb=B.shift(vector(b,v),j==0)
        # Freeze only the external infrared scale of the angular masses
        # at the mean parallax of the parent state, as in the mass prior.
        for name in ['Gaia']+modes:
            if name=='Gaia':
                t=dict(null=agree(A.plx,A.var,B.plx,B.var),A=ga+agree(ca[:,4],A.var,B.plx,B.var),
                       B=gb+agree(A.plx,A.var,cb[:,4],B.var))
                if not match:t['both']=ga+gb+agree(ca[:,4],A.var,cb[:,4],B.var)
            else:
                m=tests[name]
                t=dict(null=ref[name],A=ga+m.solve(ca,B.cal,s['par'],test=(j==0)),
                    B=gb+m.solve(A.cal,cb,sb=v['par'],test=(j==0)))
                if not match:t['both']=ga+gb+m.solve(ca,cb,s['par'],v['par'],test=(j==0))
            extend(ll,modes[0],name,t,y0,y0)
    lab=dict(tag=tag,key=key,kind='images',vis='all',law=law,matched=match,component=component,primary=primary,rep=rep,
        seed=seed,N=N,repeat=1<<rpt,guided=match,nrv=0,error=max(m.err for m in tests.values()),
        mirror=equality,check=max(A.err,B.err,g.err),axis=0.,normalization=np.mean(weights),training=0,pilot=0)
    # Repetition of any A state is relevant to the more concentrated A fit.
    track(tag,lab,vals,ll,g.da['orig'])
if __name__=='__main__':
    tag,cases,power,repeat,variants=sys.argv[1:6]
    rep,i=divmod(int(os.getenv('SLURM_ARRAY_TASK_ID',0)),len(cases.split(',')))
    k,f,h,s,a,b,m=cases.split(',')[i].split('_')
    args=(rep,int(power),int(repeat),variants.split(','))
    if k=='w33':double(tag,int(b),int(a),int(m),*args)
    else:single(tag,k,f,h,s,int(a),int(m),*args)
