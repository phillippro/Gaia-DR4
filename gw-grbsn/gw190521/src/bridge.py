"""Independent joint-target runs and reciprocal checks of the binary predictive density.

The predictive ordinate is a ratio of normalizers. In addition to simple importance
sampling from the training fit, use a bounded two-sided bridge. The visit enters
the joint proposals only. The training-only results are always reported separately.
"""
from run_binary import *
from scipy.special import expit
from scipy.optimize import brentq
PAIRS={'base':('joint',[811,812,813,814]),'wide':('widejoint',[891,892,893])}

def balance(logit_a,logit_b,wa,wb):
    # r = mean_T[ell / (r+ell)] / mean_J[1 / (r+ell)]
    f=lambda y:wa@expit(logit_a-y)-wb@expit(y-logit_b)
    y=brentq(f,-200.,20.,xtol=1.e-12)
    return y,2*(wa@expit(logit_a-y))
def weights(st,ev):
    ll,lp,*_=posterior(ev,st)
    return ll,lp,ll+st['offset']
def lmean(a):return logsumexp(a)-np.log(len(a))
def diagnostics(ev,sa,sb):
    ll,pa,a=weights(sa,ev)
    llb,pb,b=weights(sb,ev)
    b=b+pb
    wa=softmax(a);wb=softmax(b)
    y,overlap=balance(pa,pb,wa,wb)
    return dict(bridge=y,forward=logsumexp(np.log(wa)+pa),direct=lmean(b)-lmean(a),
        reverse=-logsumexp(np.log(wb)-pb),overlap=overlap,ess_T=ess(wa),ess_J=ess(wb),
        lnZT=lmean(a),lnZJ_plus_const=lmean(b),max_T=wa.max(),max_J=wb.max(),
        overlap_ess_T=ess(wa*expit(pa-y)),overlap_ess_J=ess(wb*expit(y-pb)))
def combined(y,ev,sa,sb):
    # mixture equally weighted in the two posterior measures, normalized separately
    ll,pa,a=weights(sa,ev)
    llb,pb,b=weights(sb,ev)
    b+=pb
    st={k:np.concatenate((sa[k],sb[k])) for k in sa}
    # sample size factors are included even for unequal ensembles
    st['offset']=np.r_[a-logsumexp(a)-ll-np.logaddexp(0.,pa-y),
                        b-logsumexp(b)-llb-np.logaddexp(0.,pb-y)]
    assert abs(logsumexp(st['offset']+np.r_[ll,llb]))<1.e-8
    return st
def summary(d,st,ev,label):
    record=[]
    for stage in ['train','joint']:
        w,m,s=bound_w(st,ev,stage)
        _,inv=np.unique(d['parent']+d['block']*10000,return_inverse=True)
        lineage=np.bincount(inv,weights=w)
        q={'sample':label,'stage':stage,'N':len(w),'ESS':ess(w),'largest':w.max(),
              'lineage_ESS':ess(lineage),'lineage_max':lineage.max()}
        for level in (1.,1.25,1.5,2.):
            for key in ['ratio','ratio2','ratio4']:
                trigger=d[key]>=level
                den=w@trigger
                q[key+'_'+str(level)]=den
                if key=='ratio' and level==1.5:
                    active=np.bincount(inv,weights=w*trigger)
                    q['spike_n']=int(trigger.sum())
                    q['spike_lineages']=int((active>0).sum())
                    q['spike_family_ess']=ess(active) if den>0 else 0.
        for key in ['q','rho','s','tE']:
            a,b,c=quant(st[key],w,[.16,.5,.84])
            q[key+'_16']=a;q[key+'_50']=b;q[key+'_84']=c
        q.update(te_over_160=w@(st['tE']>160),rho_over_024=w@(st['rho']>.24),
                     small_source=w@prob_leq(m,s,st['cap'],.11),
                     bright_source=w@(1-prob_leq(m,s,st['cap'],.55)))
        record.append(q)
    return record
def link(family='base'):
    tag,js=PAIRS[family];ts=SETS[family]
    da=load(family,ts);db=load(tag,js)
    ev=Event();wide=family=='wide'
    sa=stats(ev,da,wide);sb=stats(ev,db,wide)
    data={k:np.concatenate([da[k],db[k]]) for k in da}
    res=[];masses=[]
    # Estimate each pair independently, then estimate from all training and all joint draws.
    for i,(a,b) in enumerate(list(zip(ts,js))+[(None,None)]):
        name='all' if a is None else str(a)+'_'+str(b)
        ita=sa['block']==a if a is not None else np.ones(len(da['ll']),bool)
        itb=sb['block']==b if b is not None else np.ones(len(db['ll']),bool)
        ta=selection(sa,ita);tb=selection(sb,itb)
        rec=dict(pair=name,**diagnostics(ev,ta,tb))
        print('diagnostics',name,*[round(rec[k],4) for k in ['forward','bridge','direct','reverse','overlap','overlap_ess_T','overlap_ess_J']],flush=True)
        res.append(rec)
        st=combined(rec['bridge'],ev,ta,tb)
        dd=selection(data,np.r_[ita,itb])
        masses+=summary(dd,st,ev,name)
    write('bridge_'+family+'.csv',res)
    write('bridge_mass_'+family+'.csv',masses)
    # Joint-only empirical distribution, an independent check of the gap.
    jj=summary(db,sb,ev,'joint_only')
    write('joint_only_'+family+'.csv',[jj[1]])
    name='wide_binary' if wide else 'binary'
    # Remap pairs for in-sample inter-run diagnostics in the colour tests.
    for t,j in zip(ts,js):st['block'][st['block']==j]=t
    np.savez_compressed(ROOT/'tmp'/('bridge_'+family+'.npz'),**st)
    r,comp,a,v=score(ev,name,st,detail=True)
    assert abs(r['logp']-rec['bridge'])<1.e-6
    print('pooled',r['median'],r['tail'],r['logp'],r['t4_logp'],flush=True)
    out=[r]
    write('bridge_scores_'+family+'.csv',out)
    for span in [.2,.5]:
        u=score(ev,name,st,'G'+str(round(span*100)),span=span,detail=False)[0]
        out.append(u)
    for label,lo in [('bright',.55)]:
        out.append(score(ev,name,st,label,lo=lo)[0])
    for case,mask in [('stellar',st['q']>.1),('low_q',st['q']<=.1)]:
        out.append(score(ev,name,st,case,mask=mask)[0])
    write('bridge_scores_'+family+'.csv',out)
    # Use the two fitted posterior measures for both numerator and denominator.
    physical_rec,vel=feasible(st,ev,name)
    write('bridge_physical_'+family+'.csv',physical_rec)
    write('bridge_speeds_'+family+'.csv',vel)
    return res
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('family',choices=PAIRS)
    a=p.parse_args()
    link(a.family)
