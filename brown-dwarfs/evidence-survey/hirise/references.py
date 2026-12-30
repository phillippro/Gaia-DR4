"""On-star checks after HD 206893 B and before the c window."""
from geometry import *
from calibrate import process
def run():
    rows=[]
    with np.load(D/'sepB.npz') as f:base=f['trace']
    for lab,k in [('post',key('2025-09-11T02:38:32.886')),('before',key('2025-09-11T03:07:39.752'))]:
        row,v=read(k);p,w=profile(v,base)
        print(lab,p,flush=True)
        row.update(p,role=lab)
        try:
            tr,ch=traces(v)
            star=extract(v,tr,0.)[0]
            row.update(width50=np.median([r['sigma_conv'] for r in ch]),dy=np.median(tr-base))
            np.savez_compressed(D/(lab+'.npz'),star=star)
            process(lab)
        except (TypeError,AssertionError,ValueError) as e:row['issue']=str(e)[:80]
        rows.append(row)
    save('star_test.csv',rows)
if __name__=='__main__':run()
