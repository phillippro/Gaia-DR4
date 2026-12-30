"""Pool the HIP 66074 posterior without copying raw velocity or orbit draws."""
import epoch21 as e
from epoch21 import *
F=HERE/'hip_pool'
def collect(tag,fr):
    parts=[];checks=[]
    for i in range(6):
        stem=f'{tag}_{fr}_std_core_{i}'
        with np.load(STORE/(stem+'.npz'))as z:
            parts.append({k:z[k]for k in z.files})
        r=read(FOLDER/(stem+'.csv'))
        assert len(r)==36
        for d in r:
            k=d['mask']
            if d['prior']!='isotropic' or d['rv']!='RVS' or int(d['guard_min']):continue
            a=parts[-1]
            calc=logsumexp(a[k]+a['gaia'])-np.log(len(a['gaia']))
            checks.append(abs(calc-float(d['logint'])))
    assert max(checks)<2.e-8
    return {q:np.concatenate([r[q]for r in parts])for q in parts[0]},max(checks)
def pool(tag,fr):
    a,err=collect(tag,fr)
    p=a['p'];n=len(p);a['Tperi']=p[:,2]+j21.V0;a['omega']=p[:,3]*360./T
    a['pericentre']=((a['m1']+a['m2'])/J*(a['period']/Y)**2)**(1./3.)*(1.-a['outer_e'])
    assert n==6*65536
    results=[]
    for pole,tilt in [('isotropic',np.zeros(n)),('uniform_i',np.log(2./math.pi)-.5*np.log1p(-a['ci']**2))]:
        for name in ['planet','mirror','both']:
            for guard in ([0,5,8]if name=='both'else [0]):
                before='planet'if name=='both'else'ref'
                accepted=a['guard']>=guard
                src=np.where(accepted,a[before]+tilt+a['gaia'],-np.inf)
                ell=np.where(accepted,a[name]+tilt+a['gaia'],-np.inf)
                L=logsumexp(ell);w=np.exp(ell-L);v=np.exp(src-logsumexp(src))
                q=dict(tag=tag,frame=fr,prior=pole,mask=name,guard_min=guard,used=len(w),replay=err,
                    pass_rate=accepted.mean(),paired=L-logsumexp(src),odds=np.exp(L-logsumexp(src)),ess=1./(w@w),
                    peak=max(w),above1=w@(a['M']>1.),above3=w@(a['M']>3.),above13=w@(a['M']>13.),
                    tilt15=w@(a['tilt']<15.),B1=w@(a['Bmass']>1.),B5=w@(a['Bmass']>5.),B1_ref=v@(a['Bmass']>1.),
                    B5_ref=v@(a['Bmass']>5.),Balpha01=w@(a['Balpha']>.1),Balpha01_ref=v@(a['Balpha']>.1))
                for name1 in ('P K e Tperi omega M i_north tilt alpha plx period m1 m2 pericentre outer_e Bmass PB Balpha q').split():
                    qstats(q,name1,w,a[name1])
                    if name1 in ('Bmass','PB','Balpha','q'):qstats(q,'control_'+name1,v,a[name1])
                results.append(q)
    F.mkdir(exist_ok=True)
    print(tag,fr,err,len(results),results[0]['M50'],results[0]['M95'],results[0]['odds'],flush=True)
    write(F/f'{tag}_{fr}.csv',results)
def main():
    idx=int(os.getenv('SLURM_ARRAY_TASK_ID',0))
    pool(*[('heFull','none'),('heFull','hip'),('heShort','hip')][idx])
if __name__=='__main__':main()
