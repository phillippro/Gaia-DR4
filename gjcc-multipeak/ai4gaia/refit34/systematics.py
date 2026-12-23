"""Check whether cubic bending survives nearby reference and scan geometry controls.

Run on the 34-source epoch.json.gz extract and saved common_mode.csv, or
the full v0.6 SB.json.gz observed archive and ordered refit_34.csv list. Use only actual DR4 transit IDs, never floating-point IDs.
This is a diagnostic, not a period estimator or model-selection threshold.
"""
from argparse import ArgumentParser
import csv, gzip, json
from pathlib import Path
from collections import defaultdict
import numpy as np

def series(d,apply=True):
    m,z,ep=d['metadata'],d['summary'],d['epochs']
    t,p,pf,y,sig,tid=[np.asarray(ep[k]) for k in
                      't_ast_yr psi plx_factor ast_obs ast_err transit_id'.split()]
    ix=np.argsort(t)
    t,p,pf,y,sig,tid=[a[ix] for a in (t,p,pf,y,sig,tid)]
    sig=sig*z['k']
    if apply:
        y-=perspective(m,t,p,pf)
    return t,p,pf,y,sig,tid,m['bp_rp']

def perspective(m,t,p,pf):
    from gaiamock import dr4
    inp=dr4.perspective_inputs({k:v for k,v in m.items() if v is not None})
    return dr4.perspective_correction(t,p,pf,**inp) if inp is not None else np.zeros_like(t)

def linear(t,p,pf):
    s,c=np.sin(p),np.cos(p)
    return np.column_stack([s,c,pf,t*s,t*c])

def residual(y,sig,X):
    b,_,rank,_=np.linalg.lstsq(X/sig[:,None],y/sig,rcond=None)
    assert rank==X.shape[1]
    return y-X@b,b

def references(data,exclude):
    # Same v0.6 region, separate stars. Avoid using any of the 34 as a reference.
    groups=defaultdict(list)
    for sid,d in data.items():
        if sid in exclude or d['summary']['n_usable']<30:
            continue
        t,p,pf,y,sig,tid,_=series(d)
        if np.ptp(t)<1:
            continue
        r,_=residual(y,sig,linear(t,p,pf))
        if np.sum((r/sig)**2)/(len(t)-5)>1.5:
            continue
        groups[d['summary']['region']].append(np.column_stack([t,(tid>>15)&1,r]))
    refs={}
    for region,rows in groups.items():
        a=np.vstack(rows)
        for field in (0,1):
            b=a[a[:,1]==field]
            refs[region,field]=b[b[:,0].argsort()],len(rows)
    return refs

def commonmode(refs,region,t,tid):
    # Median in mas over +/-90s. Sparse matches are left uncorrected.
    out=np.zeros(len(t))
    n=np.zeros(len(t),int)
    for j,f in enumerate((tid>>15)&1):
        a,nref=refs[region,f]
        left,right=np.searchsorted(a[:,0],t[j]+np.array([-90.,90.])/(86400*365.25))
        n[j]=right-left
        if n[j]>=8:
            out[j]=np.median(a[left:right,2])
    return out,n,nref

def diagnostic(t,p,pf,y,sig,tid,T,offset):
    B=linear(t,p,pf)
    s,c=B[:,0],B[:,1]
    J=np.column_stack([t*t*s/2,t*t*c/2,t**3*s/6,t**3*c/6])
    H=np.column_stack([np.sin(3*p),np.cos(3*p),np.sin(5*p),np.cos(5*p)])
    F=np.column_stack([T,2*((tid>>15)&1)-1.])
    X=(B,np.c_[B,J],np.c_[B,H,F],np.c_[B,H,F,J])
    def scores(y,keep):
        train=[];test=[]
        for x in X:
            r,b=residual(y[keep],sig[keep],x[keep])
            train.append(np.sum((r/sig[keep])**2))
            test.append(np.sum(((y[~keep]-x[~keep]@b)/sig[~keep])**2))
        return np.array(train),np.array(test)
    full=np.ones(len(t),bool)
    v,_=scores(y,full)
    u,_=scores(y-offset,full)
    groups=np.cumsum(np.r_[True,np.diff(t)>4/365.25])
    gains=[];prediction=np.zeros(4)
    for g in np.unique(groups):
        fit,test=scores(y-offset,groups!=g)
        gains.append(fit[2]-fit[3])
        prediction+=test
    return dict(groups4d=int(groups[-1]),raw_gain=v[0]-v[1],
                raw_controlled_gain=v[2]-v[3],corrected_gain=u[0]-u[1],
                controlled_gain=u[2]-u[3],min_delete_gain=min(gains),
                cv_gain=prediction[2]-prediction[3],
                raw_nuisance_gain=v[1]-v[3],nuisance_gain=u[1]-u[3],
                cv_nuisance_gain=prediction[1]-prediction[3],
                redchi2_15=u[3]/(len(t)-15))

def write(path,records):
    with open(path,'w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=records[0],lineterminator='\n')
        w.writeheader()
        w.writerows(records)

def main():
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('archive',type=Path,help='epoch.json.gz or full v06/external/field/SB.json.gz')
    mode=parser.add_mutually_exclusive_group(required=True)
    mode.add_argument('--rebuild',type=Path,metavar='TARGETS',help='rebuild all controls with SB.json.gz and refit_34.csv')
    mode.add_argument('--controls',type=Path,metavar='TABLE',help='replay with common_mode.csv')
    parser.add_argument('--out',type=Path,default=Path('.'))
    args=parser.parse_args()
    args.out.mkdir(exist_ok=True,parents=True)
    with (gzip.open if args.archive.suffix=='.gz' else open)(args.archive) as f:
        data=json.load(f)
    if args.rebuild:
        from gaiamock import dr4
        with open(args.rebuild) as f:
            ids=[d['source_id'] for d in csv.DictReader(f)]
        assert len(set(ids))==len(ids)==34 and set(ids).issubset(data)
        refs=references(data,set(ids))
    else:
        control={}
        with open(args.controls) as f:
            for row in csv.DictReader(f):
                key=row['source_id'],int(row['transit_id'])
                assert key not in control
                control[key]=row
        ids=list(dict.fromkeys(s for s,_ in control))
        assert len(ids)==34 and set(ids).issubset(data)
    summary=[];table=[]
    for sid in ids:
        d=data[sid]
        t,p,pf,y,sig,tid,color=series(d,apply=False)
        assert d['summary']['n_usable']==len(t)
        if args.rebuild:
            offset,n,nref=commonmode(refs,d['summary']['region'],t,tid)
            delta=perspective(d['metadata'],t,p,pf)
            T=dr4.field_template(t,tid,color)
            Z=round(dr4.template_score(t,p,pf,y-delta,sig,T),8)
            for i,r in enumerate(tid):
                table.append(dict(source_id=sid,transit_id=r,n_ref=n[i],correction_mas=offset[i],
                                  perspective_mas=delta[i],T_mas=T[i],region_refs=nref,field_Z=round(Z,8)))
        else:
            rows=[control[sid,r] for r in tid]
            n,offset,delta,T=[np.array([float(row[k]) for row in rows]) for k in
                ['n_ref','correction_mas','perspective_mas','T_mas']]
            nref=int(rows[0]['region_refs'])
            Z=float(rows[0]['field_Z'])
        stats=diagnostic(t,p,pf,y-delta,sig,tid,T,offset)
        summary.append(dict(source_id=sid,n=len(t),region_refs=nref,
                            matched=int((n>=8).sum()),median_refs=np.median(n),
                            median_abs_uas=1000*np.median(abs(offset)),
                            field_Z=round(Z,6),
                            **{k:round(float(v),6) for k,v in stats.items()}))
    write(args.out/'systematics.csv',summary)
    if args.rebuild:
        write(args.out/'common_mode.csv',table)
    print(len(summary),'sources and',sum(s['n'] for s in summary),'transits',sum(s['matched'] for s in summary),'matched')
if __name__=='__main__':
    main()
