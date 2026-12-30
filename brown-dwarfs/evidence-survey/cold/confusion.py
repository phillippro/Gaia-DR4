"""Geometric censorship and nearby-background control for w09.

A geometric mask is defined using only catalogue locations, time and
scan angle. The second field object is checked in a separate fit.
"""
from baseline import *
import baseline as bs
import curvature as cr
prior_scan=ll.scans
ll.SYSTEMS['c09']=dict(systems['w09'],key='c09',b_id='318121218229077632')
ll.SCALES['c09']=ll.SCALES['w09']
def screened(k,tags):
    data,attr,common=prior_scan(k,tags)
    tt=tags.intersection({'maskAL','maskAC','maskBoth','maskHard','maskMid','maskHigh','drop1','drop2','drop3','drop4','drop5','drop6'})
    if not tt:return data,attr,common
    assert k=='w09' and len(tt)==1
    vec={r['transit']:r for r in read(F/'projections09.csv') if r['mode']==attr[0]['mode']}
    label=next(iter(tt))
    keep=[]
    T0=min(float(r['t'])for r in attr);T1=max(float(r['t'])for r in attr)
    for j,t in enumerate(attr):
        if t['body']=='A':keep.append(j);continue
        x=vec[t['transit_id']];a,b=abs(float(x['al'])),abs(float(x['ac']))
        # If either projection lies along the narrow part of a PSF
        # one may be concerned about PSF wings. The most severe cuts
        # are intentionally much broader than a plausible core overlap.
        if label.startswith('drop'):
            sec=min(6,1+int(6*(float(t['t'])-T0)/(T1-T0)))
            good=sec!=int(label[-1])
        else:
            good=dict(maskAL=a>1200.,maskAC=b>1200.,maskBoth=min(a,b)>500.,
              maskMid=min(a,b)>900.,maskHard=min(a,b)>1200.,maskHigh=max(a,b)<3100.)[label]
        if good:keep.append(j)
    ix=set(keep)
    assert sum(attr[j]['body']=='B'for j in keep)>=14
    for j in keep:
        if data[j][9] and j-1 not in ix:data[j][9]=0.
    return [data[j]for j in keep],[attr[j]for j in keep],common
ll.scans=screened
class Test(Plates):
    def __init__(self,c,m,extra=0):
        super().__init__(c,m,extra)
        if self.key=='c09':
            assert 'ps' not in self.tags and 'free' not in self.tags
            # The field object has its own unrestricted parallax to
            # practical precision (proper 40 mas difference prior).
            for label,a in self.xy:
                if label=='pf':a*=200.
            self.rebuild()
    def samples(self,*args,**kw):
        a,ix,x,p,z=super().samples(*args,**kw)
        a['field_pi']=a['pi']+x[:,62]*(40. if self.key=='c09'else 2. if 'free'in self.tags else .20)
        return a,ix,x,p,z
ls.Basis=cr.Curve=bs.Plates=Test
def case(tag):
    if tag.startswith('field'):
        return 'c09-fine-deltaPi-noper'+('-angleB'if tag=='fieldAngle' else '')
    return 'w09-fine-deltaPi-ps-'+tag
def main():
    task=sys.argv[1]
    tags=sys.argv[2].split(',')
    i=int(os.environ.get('SLURM_ARRAY_TASK_ID',0))
    r,j=divmod(i,len(tags));c=case(tags[j])
    if task=='check':
        x=[];rng=np.random.default_rng(40220)
        for tag in tags:
            for mod in (0,2):
                h=Test(case(tag),mod)
                err=max(h.inspect(a)for a in rng.uniform(.02,.94,size=(5,h.npar)))
                nA=sum(h.data[:h.nGaia,7]==0)
                x.append(dict(case=h.name,m=mod,nA=nA,nB=h.nGaia-nA,nPS=(h.ng-h.nGaia)//2,err=err))
                print(x[-1],flush=True)
        write(OUT/sys.argv[3],x)
    elif task=='curve':
        for suf in ('','-bend-low','-bend','-bend-high','-bend-jerk-low','-bend-jerk','-bend-jerk-high'):
            cr.compare(c+suf,0,103)
    elif task=='fit':
        return one(c,int(sys.argv[5]),r+int(sys.argv[4]),int(sys.argv[3]))
    else:raise ValueError(task)
if __name__=='__main__':main()
