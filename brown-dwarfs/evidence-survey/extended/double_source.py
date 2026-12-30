"""Gaia combined double-source fits for SCR 0838-5855. Treat each
shared image as one joint two-position measurement. Explore correlation
of the extra noise, then replace the differential part only. No second
likelihood for any image sample or for the published mass estimate.
"""
from pathlib import Path
import os,sys
F=Path(__file__).resolve().parent
sys.path.insert(0,str(F.parent/'paired'))
import search as sr,check,check_extended as ce,likelihood as ll,extended as ex
from likelihood import np,parse,write,read
tab={r['transit']:r for r in read(F/'windows/scr83_combined.csv')}
scan0=ll.scans
def scans(k,tags):
    assert k=='scr83'
    u,rows,cm=scan0(k,tags)
    pick=tags&{'gaussian','moffat','core','tilt'}
    ok=np.ones(len(rows),bool)
    for i,(v,g) in enumerate(zip(u,rows)):
        if g['body']=='A':continue
        r=tab[g['transit_id']]
        if 'both' in tags:ok[i]=r['variants']=='4'
        if 'inner' in tags:ok[i]=r['inner']=='1'
        if 'agree' in tags:ok[i]=r['repeatable']=='1'
        if 'spread' in tags:
            delta=[float(r[m+'_shift']) for m in ('gaussian','moffat','core','tilt') if r[m+'_shift']]
            v[4]=np.hypot(v[4],max(1.,np.sqrt(np.mean(np.square(delta)))) if delta else 6.)
        if pick and ok[i]:
            name,=pick
            assert r[name+'_shift'],(k,tags,r['transit'])
            v[3]+=float(r[name+'_shift'])
            v[4]=np.hypot(v[4],float(r[name+'_sigma']))
    # Keep the A position even if the differential information is masked.
    for i,q in enumerate(u):
        if q[9]:
            assert rows[i]['transit_id']==rows[i-1]['transit_id']
            if not ok[i-1]:q[9]=0.
    return [z for z,b in zip(u,ok) if b],[z for z,b in zip(rows,ok) if b],cm
ll.scans=scans;ll.lib=lambda orig=ll.lib:orig('double_source.so')
class Pair(ex.Extended):
    def __init__(self,c,model=0):
        super().__init__(c,model)
        assert not self.law and self.close and not len(self.rv)
        self.rho={'posR':.70,'negR':-.70,'baseR':0.,'freeR':None}[next(iter(self.tags&{'posR','negR','baseR','freeR'}))]
        if self.rho is None:self.dim+=1
    def vector(self,z):
        if self.rho is None:
            u=z[self.iSig]
            p=super().vector(np.r_[z[:self.iSig],z[self.iSig+1:]])
            p[11]=.85*(2*u-1.)
        else:
            p=super().vector(z)
            p[11]=self.rho
        return p
    def summarize(self,x,p,m,w,q):
        super().summarize(x,p,m,w,q)
        for lab,t in zip(('05','16','50','84','95'),q(p[:,11],w)):x['rho'+lab]=t
        x['B_lt80']=w@(m[:,5]<80.)
        x['rhoPos']=w@(p[:,11]>0.)
def design(h,p):
    A,y,C=check.design(h,p)
    u=np.flatnonzero(h.data[:,9])
    C[u,u-1]+=p[11]*p[4]*p[5]
    C[u-1,u]=C[u,u-1]
    return A,y,C
ce.design=design;ce.Extended=sr.Likelihood=Pair
sr.ROOT=F.parent/'outputs/dipd';sr.S=F/'dipd'
def test(cases,r=0):
    out=[]
    for c in cases:
        for j in range(4):
            h=Pair(c,j);count=0;delta=[]
            assert len(h.im)==1 and sum(h.data[:,9])==sum(h.data[:h.nGaia,7])
            if not r:
                rng=np.random.default_rng(sr.seed(c,j,0,72864))
                z=rng.uniform(.08,.92,(5000,h.dim))
            else:
                with np.load(sr.root(c,j,r-1)) as f:
                    w=f['w'];i=np.random.default_rng(sr.seed(c,j,r,273611)).choice(len(w),6,p=w)
                    z=f['U'][i];cur=f['ll'][i]
            for index,v in enumerate(z):
                a,p,m=h.get(v)
                if a<-1.e80:continue
                if r:assert abs(a-cur[index])<1.e-6
                d=ce.reference(h,p)
                delta.append(max(abs(d[-1]-a),np.max(abs(d[3]-m[30:41])),abs(m[0]-d[0])))
                count+=1
                if count>=6:break
            assert count==6 and max(delta)<3.e-6,(c,j,count,delta)
            out.append(dict(case=c,model=j,n=count,nPair=int(h.data[:,9].sum()),rep=r-1,error=max(delta)))
    return out
if __name__=='__main__':
    task=sys.argv[1];cases=sys.argv[2].split(',')
    ix=int(os.getenv('SLURM_ARRAY_TASK_ID','0'))
    if task in ('check','verify'):
        out=sum([test(cases,m) for m in ([0] if task=='check' else [1,2])],[])
        write(F/sys.argv[3],out);print(len(out),max(v['error'] for v in out))
    elif task=='fit':
        r,i=divmod(ix//4,len(cases))
        sr.one(cases[i],ix%4,r,int(sys.argv[3]))
    elif task=='bridge':
        r,i=divmod(ix,len(cases))
        sr.bridge(cases[i],r,int(sys.argv[3]))
