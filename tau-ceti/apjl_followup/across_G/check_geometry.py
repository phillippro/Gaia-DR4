#!/usr/bin/env python3
"""A small, observation-independent scan geometry test. Requires NumPy only.

Supply a TSV with columns year_offset, east, north, mu_e, mu_n, pf. Position
and proper-motion columns include any adopted perspective factors. year_offset
is barycentric time in Julian years from 2017.5. The orbit is that of the
photocentre, with angles in degrees and periastron in days from 2017.5.
"""
from pathlib import Path
import argparse,csv,json
import numpy as np

def residual(X,V):
    b,_,r,_=np.linalg.lstsq(X,V,rcond=None)
    if r!=X.shape[1]:raise ValueError('Rank-deficient nuisance matrix')
    return V-X@b

def prediction(t,X,period,ecc,epoch,inc,node,arg,axis):
    """Independent east/north construction, with no imported orbit code."""
    if not (0<=ecc<1 and period>0 and axis>0):raise ValueError('Require 0 <= e < 1, P > 0, alpha > 0')
    M=2.*np.pi*((365.25*t-epoch)/period%1.)
    a,b=np.zeros_like(t),np.full_like(t,2*np.pi)
    for _ in range(55):
        E=(a+b)*.5
        sel=E-ecc*np.sin(E)<M
        a[sel]=E[sel]
        b[~sel]=E[~sel]
    i,O,w=np.radians([inc,node,arg])
    r=axis*(1.-ecc*np.cos(E))
    f=np.arctan2(np.sqrt(1.-ecc**2)*np.sin(E),np.cos(E)-ecc)
    u=r*np.cos(f+w)
    v=r*np.sin(f+w)*np.cos(i)
    return X[:,0]*(np.sin(O)*u+np.cos(O)*v)+X[:,1]*(np.cos(O)*u-np.sin(O)*v)

def cosine(X,y,weights=None):
    w=np.ones(len(X)) if weights is None else np.sqrt(np.asarray(weights))
    if np.any(w<=0) or not np.isfinite(w).all():raise ValueError('Expect finite, positive weights')
    v,d=residual(X*w[:,None],np.column_stack([y,-np.ones(len(y))])*w[:,None]).T
    den=np.linalg.norm(v)*np.linalg.norm(d)
    if den<1.e-16:raise ValueError('Unidentifiable template or constant')
    return v@d/den

def measure(t,X,period,ecc,epoch,inc,node,arg,axis):
    t=np.asarray(t,dtype=float);X=np.asarray(X,dtype=float)
    if X.shape!=(len(t),5) or len(t)<10:raise ValueError('Provide at least ten observations and five nuisance columns')
    if not np.isfinite(X).all() or not np.isfinite(t).all():raise ValueError('Missing visit times or geometry')
    y=prediction(t,X,period,ecc,epoch,inc,node,arg,axis)
    v,d=residual(X,np.column_stack([y,-np.ones(len(t))])).T
    r=residual(X[:,:4],y)
    def response(p):
        theta=2.*np.pi*365.25/p*t
        B=np.column_stack([X[:,:2]*q[:,None] for q in [np.cos(theta),np.sin(theta)]])
        fit=residual(residual(X,B),d)
        return 1.-(fit@fit)/(d@d)
    return dict(n=len(t),C=cosine(X,y),equivalent_AL_offset=-v@d/(d@d),
          parallax_loss=1.-v@v/(r@r),rms_before_parallax=np.mean(r*r)**.5,
          rms_after_parallax=np.mean(v*v)**.5,circular_offset_power_at_period=response(period),
          circular_offset_power_at_year=response(365.25))

def rowargs(r):
    return [float(r[k]) for k in ['P','e','t0','inc','node','omega']]+[1000.*float(r['alpha'])]
def main():
    here=Path(__file__).resolve().parent/'out'
    q=argparse.ArgumentParser(description=__doc__)
    q.add_argument('--table',type=Path,default=here/'scans.tsv',help='Input TSV. Mu columns are the actual coefficients, not fitted proper motions.')
    q.add_argument('--source',help='Gaia DR4 source ID as a decimal string')
    q.add_argument('--label',help='Example label in out/orbits.tsv, e.g. "Tau Ceti". Default without other arguments is Tau Ceti.')
    q.add_argument('--orbit',nargs=7,type=float,metavar=('P_d','e','t0_d','i_deg','node_deg','omega_deg','axis_uas'))
    a=q.parse_args()
    sid=a.source
    if a.orbit is not None:
        if a.label:q.error('Select one of --label and --orbit')
        params=a.orbit
    else:
        if not sid and not a.label:a.label='Tau Ceti'
        file=here/('orbits.tsv' if a.label else 'oa_elements.tsv')
        with file.open() as f:
            rows=[s for s in csv.DictReader(f,delimiter='\t') if (s['label']==a.label if a.label else s['source_id']==sid)]
        if len(rows)!=1:q.error('Expected one solution. Supply its name or orbital elements.')
        if sid and sid!=rows[0]['source_id']:q.error('Source and case do not agree')
        params=rowargs(rows[0]);sid=rows[0]['source_id']
    with a.table.open() as f:
        tab=[r for r in csv.DictReader(f,delimiter='\t') if sid is None or r.get('source_id')==sid]
    if len({r.get('source_id') for r in tab})>1:q.error('Use --source to select one star')
    if not tab:q.error('No matching scans')
    t=[r['year_offset'] for r in tab]
    X=[[r[k] for k in ['east','north','mu_e','mu_n','pf']] for r in tab]
    z=measure(t,X,*params)
    print(json.dumps(dict(source_id=tab[0].get('source_id'),AL_units='microarcseconds',**z),indent=2,allow_nan=False))
if __name__=='__main__':main()

