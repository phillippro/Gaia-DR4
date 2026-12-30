"""Prepare additional public GRAVITY visits. Never insert peaks into the primary data."""
from prepare import *
FIELDS=['984_60991','72946_60023','984_59454','13724_59840','13724_60131','13724_60132','13724_60154','gqlup_59805']
def main():
    entries={int(r['id']):r for r in csv.DictReader(open(D/'prefixes.csv'))}
    arrays={};index=[]
    for key in FIELDS:
        ids,ref,center=groups[key]
        for i in ids+ref:
            assert good(FILES/(str(i)+'.fits'),entries[i])
        x=entry(key);n=len(x['x']);mid=x['t'].mean()
        index.append(dict(key=key,hd=key.split('_')[0],mjd=mid,off=' '.join(map(str,ids)),on=' '.join(map(str,ref)),
                          files=len(ids),n=n,guide_e=center[0],guide_n=center[1]))
        for k,v in x.items():arrays[key+'__'+k]=v
        print(key,n,mid,flush=True)
    with (D/'additional.csv').open('w') as f:
        w=csv.DictWriter(f,list(index[0]));w.writeheader();w.writerows(index)
    np.savez_compressed(D/'additional.npz',**arrays)
if __name__=='__main__':main()

