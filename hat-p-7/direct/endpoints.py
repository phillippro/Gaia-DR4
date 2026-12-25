"""Reconstruct physical outcomes from exported inertial states, independently of event flags."""
import argparse
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd

from analyse import RESULTS, read_table, save

norm=np.linalg.norm


def orbit(mu,x,v):
    h=np.cross(x,v)
    r=norm(x)
    a=mu/(2*mu/r-v@v)
    # Use the Laplace-Runge-Lenz vector in its expanded form.
    ecc=norm(((v@v-mu/r)*x-(x@v)*v)/mu)
    return a,ecc,(h@h)/(mu*(1+ecc)),h


def angle(h,w):
    return np.degrees(np.arctan2(norm(np.cross(h,w)),h@w))


def physical(G,m,r,position,velocity):
    """Use kinetic energy in the b versus all-stars centre-of-mass frame.

    The gravitational term uses each star individually. Both terms are
    divided by the b vs stars reduced mass to give specific energy.
    """
    idx=[i for i in range(len(m)) if i!=1]
    stars=m[idx]
    mt=stars.sum()
    centre=stars@position[idx]/mt
    x=position[1]-centre
    v=velocity[1]-stars@velocity[idx]/mt
    d=norm(x)
    extent=max(norm(centre-position[k]) for k in idx)
    threshold=max(10_000.,3*extent)
    separation=norm(position[idx]-position[1],axis=1)
    tide=2*r[1]*np.cbrt(stars/m[1])
    kinetic=.5*m[1]*(mt/(mt+m[1]))*(v@v)
    potential=G*m[1]*sum(stars/separation)
    energy=(kinetic-potential)*(1/mt+1/m[1])
    radial=(x@v)/d if d>0 else 0.
    minimum=min(norm(position[i]-position[j]) for i,j in combinations(idx,2))
    cause='active'
    for name,dist,limit in zip(('A','c','B'),separation,tide):
        if dist<limit:
            cause='impact_A' if name=='A' and dist<r[0]+r[1] else 'disruption_'+name
            break
    if cause=='active':
        if d>threshold and radial>0 and energy>0:
            cause='escape'
        elif minimum<tide[0]:
            cause='stellar_encounter'
    return dict(derived=cause,d_A=separation[0],d_c=separation[1],
                d_B=separation[2] if len(m)==4 else np.nan,
                closest_ratio=min(separation/tide),stellar_min=minimum,
                d_bary=d,escape_limit=threshold,radial_speed=radial,specific_energy=energy)


def reconstruct(record,parts,reference):
    g,j=record.group,record.j
    assert len(parts)==3+j%2 and np.array_equal(parts.body,np.arange(len(parts)))
    assert np.isfinite(parts.select_dtypes('number').to_numpy()).all()
    for k in ('yr','steps','state','gr'):
        assert (parts[k]==getattr(record,k)).all(),(g,j,k)
    assert (parts.G==39.476926421373).all()
    G=parts.G.iloc[0]
    m,r,_=reference
    assert np.array_equal(m,parts.m) and np.array_equal(r,parts.r)
    p=parts[['x','y','z']].to_numpy()
    v=parts[['vx','vy','vz']].to_numpy()
    w=parts[['wx','wy','wz']].to_numpy()
    assert norm(w[0])>0 and norm(w[1])>0 and norm(w[2:])==0
    a,e,q,h=orbit(G*sum(m[:2]),p[1]-p[0],v[1]-v[0])
    ac,ec,qc,hc=orbit(G*sum(m[:3]),p[2]-np.average(p[:2],axis=0,weights=m[:2]),
                      v[2]-np.average(v[:2],axis=0,weights=m[:2]))
    values=dict(a=a,e=e,q=q,ac=ac,ec=ec,qc=qc,psi=angle(h,w[0]),mutual=angle(h,hc),
                b_spin_angle=angle(h,w[1]),wA=norm(w[0]),wb=norm(w[1]))
    for key,value in values.items():
        assert np.isclose(value,getattr(record,key),rtol=2.e-8,atol=1.e-8),(g,j,key,value,getattr(record,key))
    check=physical(G,m,r,p,v)
    assert check['derived']==record.state,(g,j,record.state,check)
    assert (record.in_HJ==1)==(check['derived']=='active' and 0<a<.1 and e<.1)
    return dict(group=g,j=j,yr=record.yr,state=record.state,**check,**values)


def verify(folder,pairs,write=True):
    records=[]
    for prefix in ('','local_'):
        tables=sorted(p for p in folder.glob(prefix+'*_snapshots.tsv.gz')
                      if p.name.startswith('local_')==bool(prefix))
        source=folder/(prefix+'endpoints.tsv.gz')
        if not tables:
            assert not source.exists()
            continue
        data=read_table(source)
        assert not data.duplicated(['group','j','body']).any()
        groups=data.groupby(['group','j'])
        summary=pd.concat([read_table(p) for p in tables],ignore_index=True)
        last=summary[summary.snapshot=='latest']
        assert not last.duplicated(['group','j']).any()
        assert set(groups.groups)==set(zip(last.group,last.j))
        for record in last.itertuples():
            g,j=record.group,record.j
            reference=pairs[g=='rep' or g.startswith('bridgerep'),j]
            parts=groups.get_group((g,j)).sort_values('body')
            records.append(reconstruct(record,parts,reference))
    table=pd.DataFrame(records)
    assert not table.duplicated(['group','j']).any()
    table=table.sort_values(['group','j']).reset_index(drop=True)
    path=folder/'endpoint_checks.tsv'
    if write:
        save(table,path)
    else:
        pd.testing.assert_frame_equal(table,read_table(path),check_dtype=False,check_exact=False,rtol=1e-10,atol=1e-11)
    return table


def compare_exits(latest,events,verified):
    """Follow every primary 100 au crossing to the final direct observation."""
    records=[]
    for bit,label in [(2048,'wide'),(4096,'unbound')]:
        hits=events[(events['mask']&bit)!=0]
        assert (hits.d>100.).all()
        if bit==4096:
            assert (hits.e>=1.).all()
        hit=hits.set_index(['group','j'])
        assert hit.index.is_unique
        records.append(hit)
    wide,unbound=records
    terminal=verified.set_index(['group','j'])
    rows=[]
    for x in latest.itertuples():
        k=x.group,x.j
        assert (k in wide.index)==(x.t_wide100>=0)
        assert (k in unbound.index)==(x.t_lost100>=0)
        if x.t_wide100<0:
            assert x.t_lost100<0 and x.state!='escape'
            continue
        hit=wide.loc[k]
        end=terminal.loc[k]
        assert abs(end.yr-x.yr)<1.e-6 and x.state==end.derived
        assert abs(hit.yr-x.t_wide100)<1.e-6 and hit.yr<=x.yr+1.e-6
        t=e=np.nan
        if k in unbound.index:
            t=unbound.loc[k].yr
            e=unbound.loc[k].e
            assert hit.yr<=t<=x.yr+1.e-6 and abs(t-x.t_lost100)<1.e-6
        escaped=end.d_bary>end.escape_limit and end.radial_speed>0 and end.specific_energy>0
        assert (end.derived=='escape')==escaped
        rows.append(dict(group=x.group,j=x.j,id=x.id,phase=x.phase,B=x.B,
                         t_wide100=hit.yr,d_first_au=hit.d,e_first=hit.e,d_c_first_au=hit.dc,
                         t_lost100=t,e_at_lost100=e,last_yr=x.yr,last_state=x.state,
                         elapsed_yr=x.yr-hit.yr,d_A=end.d_A,d_bary=end.d_bary,
                         escape_limit=end.escape_limit,radial_speed=end.radial_speed,
                         specific_energy=end.specific_energy,escaped=int(escaped)))
    return pd.DataFrame(rows)


def local_export(directory,executable,groups,out):
    """Generate the same compact inertial-state evidence on a local machine."""
    import gzip
    import subprocess
    data=subprocess.run([str(executable),*groups],cwd=directory,stdout=subprocess.PIPE,check=True).stdout
    assert data.startswith(b'group\tj\tyr\t')
    with open(out,'wb') as sink:
        with gzip.GzipFile(filename='',mode='wb',fileobj=sink,mtime=0) as f:
            f.write(data)


if __name__=='__main__':
    from audit import check_inputs
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--folder',type=Path,default=RESULTS)
    args=p.parse_args()
    if not __debug__: raise RuntimeError('Enable assertions')
    print(verify(args.folder,check_inputs()).derived.value_counts())
