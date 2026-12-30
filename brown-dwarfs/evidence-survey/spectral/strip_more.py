"""Resolve the four surface strips for each alternative local spectrum."""
from strip_insert import *
from strip_reduce import COLS,masks
ALT=['external','soft','hard','limb0','limb9','vs8','vs11']
ROOT=sm.OUT/'strips'
def tests(label):
    for name,a,b,k,source in cases():
        if name[-1]in'0123'and name[:-1]in['gray','thermal']:
            yield name,a,b,k,label
def series(key,folder,omit=(),scale=.55):
    r=cm.pack(key,omit,scale,folder)
    y=np.column_stack([r['rigid'],r['y'].reshape(len(co.KEYS),r['n']).T]).T@r['Q']
    t=r['t'];g=cl.template(t)[:,0];g-=g.mean()
    assert abs(y.mean(1)).max()<.000001
    return t,g,y
def snapshot(parts,path,output,drop=False):
    output.mkdir(exist_ok=True,parents=True)
    rows=[];curves=[]
    for name,a,b,k,source in parts:
        for mask,omit in masks()[:6 if drop else 1]:
            data=[];s=1. if mask=='wide'else .55
            for sig in 'pn':
                t,g,y=series(sig+name,path,omit,s)
                data.append(y)
            z=cl.template(t)[:,0]
            with np.load(cl.H/'fit_standard.npz') as x:assert len(x['T'])==len(t)==22
            h=g/(g@g)
            m=.5*(data[0]-data[1]);u=.5*(data[0]+data[1])
            meta=dict(name=name,source=source,mask=mask)
            row=dict(**meta,**dict(zip(COLS,m@h)),**{l+'_center':v for l,v in zip(COLS,u@h)})
            rows.append(row)
            for j,w in enumerate(t):
                curves.append(dict(**meta,bjd=w,**dict(zip(COLS,m[:,j]))))
            print(name,mask,source,*np.round(m@h,3),flush=True)
    suffix=parts[0][0]
    bg.save(output/f'coordinates_{suffix}.csv',rows);bg.save(output/f'waves_{suffix}.csv',curves)
if __name__=='__main__':
    j=int(sys.argv[1]);selection=sys.argv[3].split(',') if len(sys.argv)>3 else ALT
    if sys.argv[2]=='inject':
        n,h=divmod(j,15);lab=selection[n]
        path=ROOT/lab;parts=list(tests(lab));assert len(parts)==8
        run(eligible()[h],[q[0]for q in parts],experiments=parts,folder=path)
    if sys.argv[2]=='collect':
        k=selection[j];path=ROOT/k
        snapshot(list(tests(k)),path,path,True)
