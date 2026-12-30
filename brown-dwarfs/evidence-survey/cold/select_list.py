"""Freeze all remaining spectrally classified systems separated by >= 2".
Use the pre-existing optical/IR classifications only, without reference to residuals.
"""
import csv, re
from pathlib import Path
P=Path(__file__).resolve().parent
D=P/'data';S=P.parent;T=S.parent/'target-selection'
def rd(f):
    with open(f,encoding='utf-8') as g:return list(csv.DictReader(g))
def save(f,d,names=None):
    with open(f,'w',newline='',encoding='utf-8')as w:
        c=csv.DictWriter(w,fieldnames=names or list(d[0]));c.writeheader();c.writerows(d)
def main():
    D.mkdir(exist_ok=True)
    old={r[k]for tab in ('overview_55','overview_blended')for r in rd(S/'results'/f'{tab}.csv')for k in ('A_id','B_id')}
    include=[];coverage=[];pairs=set()
    for r in rd(T/'additional_targets.csv'):
        a,b=r['companion_id'],r['source_id']
        why=('previous' if {a,b}&old else 'below 2 arcsec' if float(r['sep_arcsec'])<2.
             else 'no spectrum in selection' if not (r['spt_ir'] or r['spt_opt']) else 'reciprocal' if r['name']=='J0138+8110A' else 'include')
        coverage.append(dict(name=r['name'],source_id=b,companion_id=a,criterion=why))
        if why!='include':continue
        key='w'+str(len(include)+1).zfill(2)
        assert not {a,b}&pairs;pairs.update((a,b))
        include.append(dict(key=key,name=r['name'],a_id=a,b_id=b,sep=r['sep_arcsec'],spt_opt=r['spt_opt'],spt_ir=r['spt_ir'],
            A_label_input=r['companion'],B_mj=r['host_mj'],basis=r['mass_basis'],ref=r['source_url']))
    assert len(pairs)==68 and len(include)==34
    save(P/'selection.csv',include);save(P/'coverage.csv',coverage)
    ids=','.join(r[k] for r in include for k in ('a_id','b_id'))
    for tab in 'aliases gaia nss_acceleration_astro nss_masses nss_two_body_orbit nss_multiple_orbits nss_resolved_pair rotation_modulation spurious extended_xp'.split():
        f=tab+'.adql'
        q=(S/'extended/data'/f).read_text().strip()
        q,n=re.subn(r'\([0-9,]{100,}\)','('+ids+')',q)
        assert n==1
        (D/f).write_text(q+'\n')
if __name__=='__main__':main()
