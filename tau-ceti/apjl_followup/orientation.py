"""Fixed sky projections and AF counts in all bright sources in the period census."""
from paths import *
import astrometry as a
from kepler import constants,design,catalogue_record
from scipy.stats import binomtest
from types import SimpleNamespace
import sys

def alternatives():
    b=out('bright_alternatives').set_index('source_id')
    assert b.index.is_unique and len(b)==147
    data=[]
    for run in ['main','supp']:
        tab=inp('oa_'+run+'_full')
        assert set(tab.source_id)==set(b.index[b.run==run])
        for x in tab.itertuples():
            q=b.loc[x.source_id]
            name='HIP '+str(int(q.HIP)) if pd.notna(q.HIP) else 'Gaia DR4 '+x.source_id
            r=catalogue_record(x,name,'OA '+run,q.HD if pd.notna(q.HD) else 0,q.HIP if pd.notna(q.HIP) else 0)
            assert abs(x.period-q.period)<1.e-9
            r['run']=run
            data.append(r)
    z=pd.DataFrame(data)
    assert z.sky_check_uas.max()<.5 and np.isfinite(z[['omega','node','inc','t0','P','alpha','e']]).all().all()
    return z

def cosine(v,u):return (v@u)/np.sqrt((v@v)*(u@u))
def project(X,v):return a.st.residual(X,v)
def evaluate(s,r):
    z=project(s.X,np.column_stack([design(s,r)@constants(r),-np.ones(len(s.a))]))
    v,u=z.T
    n=cosine(v,u)
    info=dict(cos_minus=n,cos_abs=abs(n),pred_rms=a.st.rms(v),minus_fit=(v@u)/(u@u),eligible=a.eligible(s))
    options=a.MODELS if a.eligible(s) else ['raw']
    results=[]
    for m in range(2):
        for key in options:
            row,_=a.orbit_score(s,r,m,key)
            corr=s.corr(a.coefficients(s.sid,m,key)[0])
            pc=project(s.X,corr[:,None])[:,0]
            row.update(cos_minus=n,cos_correction=cosine(v,pc) if key!='raw' else np.nan,
                       correct_rms=a.st.rms(pc))
            results.append(row)
            if key!='raw':
                info['cos_'+key+'_'+a.st.METHODS[m]]=row['cos_correction']
    return info,results

def get_all(partial=False):
    earlier=set(read(UP/'output/comparison_stars.tsv').source_id)
    candidates=set(out('candidate_window').query('middle and candidate_type').source_id)
    assert len(earlier)==284 and len(candidates)==5
    tab=alternatives()
    if not partial:save('oa_elements',tab,17)
    cases={r.source_id:r for r in tab.itertuples()}
    allobs=a.unpack(partial=partial)
    cov=[];solutions=[];scores=[]
    print('Epoch coverage',len(allobs),flush=True)
    for j,t in enumerate(allobs.itertuples()):
        sid=t.source_id
        b=a.bright().loc[sid]
        x=a.epoch(sid)
        ng=int(x.mask.sum())
        gate=int((x.mask&(x.gate==4)).sum())
        sat=int((x.mask&x.sat).sum())
        assert (x.mask.sum(1)>=5).all() and len(x.d)==len(x.h)
        cov.append(dict(source_id=sid,G=b.phot_g_mean_mag,color=b.bp_rp,total_transits=x.raw,
            n_visit=len(x.d),groups=len(np.unique(x.groups)),published_good=b.astrometric_n_good_obs_al,used=ng,
            gate4=gate,sat=sat,f_gate=gate/ng if ng else np.nan,f_sat=sat/ng if ng else np.nan,
            early_comparison=sid in earlier,pilot=sid in a.PRIOR,candidate=sid in candidates,
            external=sid not in (earlier|a.PRIOR|candidates)))
        if sid not in cases:continue
        r=cases[sid]
        try:
            s=a.load_star(sid,r.HIP,refresh=True)
            q,rows=evaluate(s,r)
            solutions.append(dict(source_id=sid,**q))
            scores.extend(rows)
        except (ValueError,AssertionError,IndexError,np.linalg.LinAlgError) as ex:
            print('Preprocessing failure',sid,repr(ex))
            if not partial:raise
        if (j+1)%20==0:print('Processed',j+1)
    c=pd.DataFrame(cov)
    z=out('bright_alternatives')[['source_id','HIP','HD','run','period','middle','strict_sample','gclass','cclass','flags']]
    h=z.merge(c,on='source_id',validate='one_to_one').merge(pd.DataFrame(solutions),on='source_id',validate='one_to_one')
    w=pd.DataFrame(scores)
    if not partial:
        assert len(c)==226 and len(h)==147 and len(w)==2*(147+2*h.eligible.sum())
        save('epoch_statistics',c)
        save('orientation',h)
        save('orientation_scores',w)
    return c,h,w

def diagnostics(c,h,w,partial=False):
    det=[];sign=[];gain=[]
    bc=out('bright_nss')
    # A star with more than one period can occur on each side at most once.
    for family,d in [('all NSS',bc[['source_id','middle','gclass']].drop_duplicates().merge(c,on='source_id')),
                     ('supp OA',h[h.run=='supp']),('main OA',h[h.run=='main'])]:
        for (g,mid),z in d.groupby(['gclass','middle']):
            det.append(dict(family=family,g=g,middle=mid,n=len(z),visits=z.n_visit.sum(),ccd=z.used.sum(),
                    gate4=z.gate4.sum(),sat=z.sat.sum(),gate95=(z.f_gate>=.95).sum(),sat95=(z.f_sat>=.95).sum(),
                    gate_median=z.f_gate.median(),sat_median=z.f_sat.median(),sat10=z.f_sat.quantile(.1),sat90=z.f_sat.quantile(.9)))
    for run,q in h.groupby('run'):
        for group,z in [('G<4',q[q.G<4]),('G<3.81',q[q.G<3.81]),('4-6',q[q.G>=4]),('range',q[q.eligible]),
            ('inside',q[q.eligible&(q.cclass=='inside')]),('outside',q[q.eligible&(q.cclass!='inside')])]:
            for band,zz in [('central',z[z.middle]),('shoulder',z[~z.middle]),('all',z)]:
                for which,sub in [('all',zz),('strict',zz[zz.strict_sample]),('external',zz[zz.external]),('external_strict',zz[zz.external&zz.strict_sample])]:
                    if sub.empty:continue
                    common=dict(run=run,sample=group,band=band,which=which)
                    for what in ['cos_minus']+['cos_'+k+'_'+m for k in ['visits','old'] for m in a.st.METHODS]:
                        val=sub[what].dropna().to_numpy()
                        if not len(val) or len(val)<len(sub):continue
                        pos=(val>0).sum()
                        tot=(val!=0).sum()
                        sign.append(dict(**common,shape=what,n=len(val),pos=pos,med=np.median(val),med_abs=np.median(abs(val)),
                            two_sided=binomtest(pos,tot).pvalue if tot else np.nan))
                    if group not in ['range','inside','outside']:continue
                    p=w[w.source_id.isin(sub.source_id)]
                    for (m,k),v in p.groupby(['method','model']):
                        assert len(v)==len(sub)
                        r=dict(**common,n=len(v),method=m,model=k)
                        for kind in ['fixed','signed','free']:
                            vv=v['gain_'+kind]
                            r[kind+'_pos']=sum(vv>0)
                            r[kind+'_med']=np.median(vv)
                            r[kind+'_mean']=np.mean(vv)
                        r.update(scale=v.scale.median(),loss=v.parallax_loss.median())
                        gain.append(r)
    if partial:
        for key,x in [('det',det),('sign',sign),('gain',gain)]:pd.DataFrame(x).to_csv(TMP/('pre_'+key+'.tsv'),sep='\t',index=False)
    else:
        save('detector_counts',det);save('sign_counts',sign);save('orientation_gains',gain)
    for row in sign:
        if row['band']=='central' and row['which'] in ['all','external'] and ((row['sample']=='range' and row['shape']=='cos_visits_median') or (row['sample']=='G<3.81' and row['shape']=='cos_minus')):
            print(row['sample'],row['which'],row['shape'],row['pos'],row['n'],round(row['med'],3),round(row['two_sided'],6))
if __name__=='__main__':
    partial='--partial' in sys.argv
    c,h,w=get_all(partial)
    diagnostics(c,h,w,partial)

