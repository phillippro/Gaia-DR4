"""Report sensitivity of the October velocities to the spectral template.

The working choice within each wavelength set minimizes the Frobenius
distance of the measured two-by-two displacement response from identity.
Neither the orbit predictions nor the evidence changes enter this choice.
Report all masks, adjacent widths and both sets of wavelength segments.
"""
from robust_summary import *
import numpy as np
def responses():
    out=[];checks=[]
    for key,g in group(stack('gl229/late_lines_*.csv'),'design').items():
        g.sort(key=lambda r:r['epoch'])
        assert [x['epoch'] for x in g]==['7','8']
        assert min(int(x['ntrain']) for x in g)==17 and all(x['nproducts']=='2' for x in g)
        r=dict(design=key[0],band=g[0]['band'],label=g[0]['label'],calibration=g[0]['calibration'])
        z=[]
        for q in g:
            J=np.array([[float(q[j+'_to_'+i]) for j in ['common','relative']] for i in ['common','relative']])
            e=J-np.eye(2);z.append(e)
            k=q['epoch']
            for h in ('common','relative','nod_relative','nod_common','sigma_relative','sigma_common'):r[h+k]=float(q[h])
            r['response_common'+k]=J[0,0];r['response_relative'+k]=J[1,1];r['max_off'+k]=max(abs(J[0,1]),abs(J[1,0]))
        z=np.array(z)
        r.update(change=r['common8']-r['common7'],response_error=np.linalg.norm(z)/np.sqrt(2.),worst=np.max(abs(z)),
                 adequate=int(np.max(abs(z))<=.20),max_optimizer=max(floats(g,'method_error')),
                 max_old=max(floats(g,'change')),max_gradient=max(floats(g,'gradient')),max_curvature=max(floats(g,'hcheck')))
        assert r['max_optimizer']<.0001 and r['max_gradient']<.0001 and r['max_curvature']<.01
        out.append(r)
    for key,g in group(out,'band').items():
        best=min(a['response_error'] for a in g)
        for a in g:a['preferred']=int(a['response_error']==best)
        assert sum(a['preferred'] for a in g)==1
    summary('gl_line_response',sorted(out,key=lambda r:(r['band'],r['response_error'])))
    return {x['design']:x for x in out}
def forecasts(resp):
    base='gl229/phases_all_bary/october_'
    tab=stack(base+'pred_*.csv')
    if not tab:return
    out=[]
    for g,x in group(tab,'kind mode sat it').items():
        r=dict(zip('kind mode sat it'.split(),g));r['replicates']=len(x)
        assert len({z['rep'] for z in x})==len(x)
        join(r,x,'D705 D716 D750 D784 D795 D805 D816 D850 D884 D895 delta05 delta16 delta50 delta84 delta95 barychange05 barychange50 barychange95 intravisit95 sign_match',[median],[''])
        join(r,x,'ess_train draws unique n_parent',[min],[''])
        join(r,x,'training_error peak_train',[max],[''])
        out.append(r)
    summary('gl_october_pred',out)
    odds=[]
    records=stack(base+'lines_*.csv')
    fields='kind mode it design noise correction vector'
    for key,x in group(records,fields).items():
        runs={sat:{u['rep']:u for u in x if u['sat']==sat} for sat in ('0','1')}
        sel=sorted(set(runs['0'])&set(runs['1']))
        if not sel:continue
        d=dict(zip(fields.split(),key))
        d.update(n=len(sel),**{k:resp[key[3]][k] for k in ['band','label','preferred','adequate','response_error']})
        for k in ['meas7','meas8','meas_delta','drift','drift_MAD','train_relative','train_common','s7','s8','sdelta']:d[k]=x[0][k]
        a,b=[[runs[q][i] for i in sel] for q in '01']
        Z=np.array([floats(g,'lnZ') for g in (a,b)])
        ln=np.array([floats(g,'log_density') for g in (a,b)])
        pred=np.array([lse(z+v)-lse(z) for z,v in zip(Z,ln)])
        q=ln[1]-ln[0]
        d.update(log_predictive_0=pred[0],log_predictive_1=pred[1],log_change=pred[1]-pred[0],
                 factor=exp(pred[1]-pred[0]),min_diff=min(q),max_diff=max(q))
        join(d,a+b,'ess ess_train',[min],[''])
        join(d,a+b,'split peak peak_train training_error',[max],[''])
        d.update(caution=int(len(sel)<2 or min(d['ess'],d['ess_train'])<50 or max(d['peak'],d['peak_train'])>.08
            or d['split']>.4 or max(q)-min(q)>.7 or not d['adequate']))
        odds.append(d)
    if odds:summary('gl_october_update',odds)
if __name__=='__main__':forecasts(responses())

