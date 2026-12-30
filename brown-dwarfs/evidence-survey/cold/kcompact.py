"""Small working arrays used for the carbon monoxide tests on the cluster."""
from ksolve import *
def build(fname,start,end):
    q=[i for i in range(start,end) if sample(i)]
    out=np.stack([np.stack(get(i,('flux','var','aperture')))[:,6:9]for i in q]).astype('f4')
    np.savez_compressed(N/(fname+'.npz'),keys=q,data=out)
    print(fname,len(q),out.shape)
def buildref():
    d={}
    for t in [1800,1900,2200,3300,3500]:
        with np.load(N/f'bt{t}.npz')as h:
            cut=(h['wave']>22500.)&(h['wave']<25200.)
            w=h['wave'][cut];v=h['flux'][cut]
            if 'sw'in d:assert np.array_equal(d['sw'],w)
            d.update(sw=w,start=h['wave'][0]);d['s'+str(t)]=v
    with np.load(N/'atmosphere.npz')as h:
        cut=(h['wave']>22500.)&(h['wave']<25200.)
        d['b']=h['basis'][:,cut];d['w']=h['wave'][cut]
    np.savez_compressed(N/'co_ref.npz',**d)
if __name__=='__main__':
    save(N/'co_meta.csv',list(M.values()))
    if 'comparison'in sys.argv:build('co_control',76,116)
    else:
        buildref();build('co_pair',4,56);build('co_sept',0,4)
