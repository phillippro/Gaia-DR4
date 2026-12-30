"""Check the displacement from six-channel averaging for three R~4,000 sequences.
This is a local subpixel test around the measured maximum. It does not compare aliases.
"""
from map206 import *
from fringe import parts
from collect206 import FILES
def run():
    rows=[]
    for k in ['60461_B','60485_B','60515_B']:
        d=get(k)
        with np.load(FILES/('unbinned_'+k+'.npz')) as z:raw=dict(z)
        cfg=('',4,(2.045,2.405),'nominal')
        ref=pub()[k]
        a=Score(k,d,cfg);b=Score(k,raw,cfg)
        x=a.refine('file',ref);y=b.refine('file',x[:2])
        rows.append(dict(key=k,e_bin=x[0],n_bin=x[1],e_full=y[0],n_full=y[1],shift=np.linalg.norm(x[:2]-y[:2])))
        print(k,rows[-1],flush=True)
    save('unbinned',rows)
if __name__=='__main__':run()
