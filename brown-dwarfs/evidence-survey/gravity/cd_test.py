"""Diagnose the phase origin without conditioning on a fitted position."""
from astrometric import *
def coherence(o,q):
    u=(o['u']*q[0]+o['v']*q[1])*TAU*MAS
    z=np.where(o['valid'],o['z'],0.)
    v=z*np.exp(1j*u[:,None]/o['w'])
    # Mean coherent fraction on individual baselines across wavelengths,
    # and time coherence before collapsing the spectral direction.
    p=v.reshape(-1,6,len(o['w']))
    den=np.sum(abs(v))
    return np.array([np.sum(abs(v.sum(1))),np.sum(abs(p.sum(0))),np.sum(abs(p.sum((0,2))))])/den
def run(i):
    a=getdata('cd',i)
    q=a['pos']
    print(i,q,np.round(a['valid'].mean(),3),np.round(np.r_[coherence(a,q),coherence(a,q*0),coherence(a,-q)],3))
if __name__=='__main__':
    for i in sys.argv[1:]:run(int(i))
