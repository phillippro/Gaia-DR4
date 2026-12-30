"""Compact calibrated science arrays for an interferometric *diagnostic*.
Calibration is approximate because the public visibility products are time-averaged.
"""
from interferometry import *
from groups import *
from fetch_prefixes import good
KEYS=['4747_59802','4747_59804','4747_60146','72946_59244','72946_59604','190406_59827','190406_60146','190406_60176','984_59876']
def entry(key):
    ids,refs,center=groups[key];rows=[]
    for i in ids:
        for ext in exts(i):
            cal=bracket(i,refs)
            off,d,s=paired(i,cal,ext)
            off0,f,b=paired(i,refs,ext)
            x=off['l']*1.e6
            for j in range(off['n']):
                ok=~off['flag'][j]&np.isfinite(d[j]+f[j]+s[j]+b[j])&(s[j]>0)&(b[j]>0)&(x>=2.035)&(x<=2.415)
                if ok.sum()<65:continue
                out={k:off[k][j] for k in ['u','v','t']}
                out.update(x=x,d=np.where(ok,d[j],0.),s=np.where(ok,s[j],0.),d0=np.where(ok,f[j],0.),s0=np.where(ok,b[j],0.),
                           id=i,bl=j%6,ext=ext,channel=off['st'][j])
                rows.append(out)
    return {k:np.asarray([r[k] for r in rows]) for k in rows[0]}
def run():
    entries={int(r['id']):r for r in csv.DictReader(open(D/'prefixes.csv'))}
    selected=sorted(set(i for k in KEYS for row in groups[k][:2] for i in row))
    for i in selected:
        assert good(FILES/(str(i)+'.fits'),entries[i])
    # For a reproducible export, re-read all FITS tables rather than reusing array caches.
    print(len(selected),'hash-verified input prefixes')
    with open(D/'used.csv','w') as f:
        w=csv.DictWriter(f,list(entries[selected[0]]));w.writeheader()
        for i in selected:w.writerow(entries[i])
    arrays={}
    for k in KEYS:
        q=entry(k);print(k,len(q['u']),flush=True)
        for name,vals in q.items():arrays[k+'__'+name]=vals
    np.savez_compressed(D/'fringes.npz',**arrays)
if __name__=='__main__':run()

