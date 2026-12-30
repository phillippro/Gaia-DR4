"""Does Gl 229 require orbital motion, or only a mass mismatch?

H0 identifies the inner and outer dynamical masses. Hgap relaxes that
constraint but adds no motion. H3 is the interacting triple. Hold the data,
noise law, broad A model, and outer sampling realization fixed between rows.
Marginalizing A uses equal *prior* odds for its two alternatives and retains
the wide likelihood normalization. Different bands and priors are separate
sensitivity tests and never multiplied. Logarithms are natural.
"""
from robust_summary import *
import itertools, numpy as np
A='gl229/phases_all_bary/'
G='gl229/mass_gap/'
# Identical observations and mass priors for new matching runs.
LINKS={'4':'15','5':'16','6':'17','7':'18','8':'19'}
def runs(keyset):
    for m in ('0','1','mix'):
        modes=['0','1'] if m=='mix' else [m]
        reps=sorted(set(r for j,r in keyset if j in modes))
        keys=[[(j,r) for j in modes] for r in reps if all((j,r) in keyset for j in modes)]
        if keys:yield m,keys
def levels(row,fields):
    arr=np.array(fields)
    assert arr.ndim==2 and np.isfinite(arr).all()
    row.update(n=len(arr))
    return np.array([lse(v)-log(len(v)) for v in arr.T])
def odds(r,key,Z,a,b):
    v=Z[b]-Z[a]
    r['ln_'+key]=v;r['BF_'+key]=exp(v)
def diagnose(r,objs,bf):
    lo=min(float(t['ess_wide']) for t in objs);hi=max(float(t['maxwide']) for t in objs)
    spread=max(bf)-min(bf)
    r.update(min_ess_wide=lo,max_share=hi,log_spread=spread,ratio_lo=exp(min(bf)),ratio_hi=exp(max(bf)),
             caution=int(r['n']<2 or lo<50 or hi>.08 or spread>log(1.5)))
def ln(d):return float(d['baseZ'])+float(d['ln'])
def combine(cells,i,idx):return lse([ln(cells[t][i]) for t in idx])-log(len(idx))
def prepare():
    clean=stack(A+'cm_*_*.csv')
    U={}
    for t in clean:
        if t['it'] not in LINKS:continue
        k=tuple(t[x] for x in ('kind','it','mode','rep','variant','sat'))
        assert k not in U
        U[k]=t
    Q={}
    for t in stack(G+'normgap_*.csv'):
        assert t['normalization']=='2'
        k=tuple(t[x] for x in ('kind','it','mode','rep','variant','prior'))
        assert k not in Q
        Q[k]=t
    allrows=[];motions=[];calibration=[];summed=[]
    for (kind,it,m,r,v,b),t in U.items():
        if b!='0':continue
        h=U.get((kind,it,m,r,v,'1'))
        for key in ('positive','symmetric','sigma1','sigma3','sigma5'):
            g=Q.get((kind,LINKS[it],m,r,v,key))
            if g is None:continue
            assert float(t['baseZ'])==float(g['baseZ'])
            x=dict(kind=kind,it=it,mode=m,rep=r,variant=v,prior=key,baseZ=t['baseZ'],ln0=ln(t),lnGap=ln(g))
            x.update(lnGap0=ln(g)-ln(t),gap_ess=g['ess_wide'],gap_peak=g['maxwide'],null_ess=t['ess_wide'],null_peak=t['maxwide'])
            if h:
                assert float(h['baseZ'])==float(g['baseZ'])
                x.update(ln3=ln(h),ln30=ln(h)-ln(t),ln3Gap=ln(h)-ln(g),orbit_ess=h['ess_wide'],orbit_peak=h['maxwide'])
            allrows.append(x)
    for (kind,it,v,prior),a in group(allrows,'kind it variant prior').items():
        cells={}
        for x in a:
            m,r=x['mode'],x['rep']
            k=kind,it,m,r
            t=U[k+(v,'0')];h=U.get(k+(v,'1'))
            g=Q[(kind,LINKS[it],m,r,v,prior)]
            assert (m,r) not in cells
            cells[(m,r)]=(t,g,h)
        for m,kk in runs(cells):
            meta=dict(kind=kind,it=it,mode=m,variant=v,prior=prior)
            r=meta.copy()
            vals=[[combine(cells,i,idx) for i in (0,1)] for idx in kk]
            Z=levels(r,vals);odds(r,'Gap0',Z,0,1)
            diagnose(r,[cells[t][i] for idx in kk for t in idx for i in (0,1)],[y-x for x,y in vals])
            g=[cells[t][1] for idx in kk for t in idx]
            join(r,g,'frac16 frac50 frac84 missing16 missing50 missing84 total50 pair50 positive',[median],['typical'])
            calibration.append(r)
            done=[idx for idx in kk if all(cells[t][2] for t in idx)]
            if not done:continue
            z=meta.copy()
            vals=[[combine(cells,i,idx) for i in (0,1,2)] for idx in done]
            Z=levels(z,vals)
            odds(z,'Gap0',Z,0,1);odds(z,'triple0',Z,0,2);odds(z,'motion',Z,1,2)
            assert abs(z['ln_triple0']-z['ln_Gap0']-z['ln_motion'])<1.e-8
            diagnose(z,[cells[t][i] for idx in done for t in idx for i in (1,2)],[x[2]-x[1] for x in vals])
            join(z,[cells[t][2] for idx in done for t in idx],'m16 m50 m84 P16 P50 P84 under4 above2',[median],['typical'])
            motions.append(z)
    # Remove only the common velocity while retaining dynamical perturbations.
    for kind,it in sorted(set(k[:2] for k in U)):
        cells={}
        for k,x in U.items():
            if k[:2]!=(kind,it) or k[-2:]!=('half300','1'):continue
            h=U[k[:4]+('static','1')];w=U[k[:4]+('static','0')];q=U[k[:4]+('half300','0')]
            assert abs(ln(w)-ln(q))<.005
            cells[k[2:4]]=(h,x)
        for m,keys in runs(cells):
            z=dict(kind=kind,it=it,mode=m)
            vals=[[combine(cells,i,idx) for i in (0,1)] for idx in keys]
            Z=levels(z,vals)
            odds(z,'commonRV',Z,0,1)
            diagnose(z,[v for idx in keys for t in idx for v in cells[t]],[x[1]-x[0] for x in vals])
            summed.append(z)
    summary('gl_discrepancy_runs',allrows)
    summary('gl_discrepancy',calibration)
    summary('gl_motion',motions)
    summary('gl_common_velocity',summed)
    return U,Q


def predict(U,Q):
    main=stack(A+'october_lines_*.csv');gap=stack(G+'scores_*.csv')
    resp={r['design']:r for r in read('results/gl_line_response.csv')}
    inv={t:v for v,t in LINKS.items()}
    cells=defaultdict(dict)
    fields='kind it design band noise correction vector'
    for row in itertools.chain(main,gap):
        g='prior' in row
        if row['design'] not in ('48','51','57'):continue
        assert int(resp[row['design']]['adequate'])
        lab=row['prior'] if g else ('triple' if row['sat']=='1' else 'null')
        it=row['it']
        if g and it not in inv or not g and it not in LINKS:continue
        link=row['kind'],it,row['mode'],row['rep'],'half300',row['prior'] if g else row['sat']
        check=Q[link] if g else U[link]
        assert abs(float(row['lnZ'])-ln(check))<1.e-7
        assert float(row['training_error'])<.2
        rec=dict(row,it=inv[it] if g else it)
        k=tuple(rec[p] for p in fields.split())
        tag=lab,row['mode'],row['rep']
        assert tag not in cells[k]
        cells[k][tag]=row
    scoreboard=[]
    for k,sets in cells.items():
        for ref,label in (('null','positive'),('null','triple'),('positive','triple'),('sigma3','triple')):
            common={(m,r) for t,m,r in sets if t==ref and (label,m,r) in sets}
            if not common:continue
            for mode,groups in runs(common):
                r=dict(zip(fields.split(),k));rows=[]
                r.update(reference=ref,test=label,mode=mode,n=len(groups))
                arr=[]
                for idx in groups:
                    pair=[]
                    for choice in (ref,label):
                        g=[sets[(choice,*z)] for z in idx];rows.extend(g)
                        z=floats(g,'lnZ')
                        b=floats(g,'log_density')
                        assert len(z)==len(g)==len(b)
                        pair.extend([lse(z),lse([v+d for v,d in zip(z,b)])])
                    arr.append(pair)
                z0,j0,z1,j1=map(lse,np.asarray(arr).T)
                ratio=j1-z1-j0+z0
                r.update(pred0=j0-z0,pred1=j1-z1,ln_update=ratio,update=exp(ratio),ln_training=z1-z0,ln_joint=j1-j0)
                refdata=rows[0]
                for key in ('meas7','meas8','meas_delta','s7','s8','sdelta','drift','train_relative','train_common'):
                    assert max(floats(rows,key))-min(floats(rows,key))<1.e-9
                    r[key]=float(refdata[key])
                q=np.array([p[3]-p[2]-p[1]+p[0] for p in arr])
                r.update(preferred=resp[r['design']]['preferred'],low=min(q),high=max(q),split=max(floats(rows,'split')),
                    train_peak=max(floats(rows,'peak_train')),train_n=min(floats(rows,'ess_train')),
                    valid_peak=max(floats(rows,'peak')),valid_n=min(floats(rows,'ess')))
                r['caution']=int(len(groups)<2 or min(r['valid_n'],r['train_n'])<50 or
                    max(r['valid_peak'],r['train_peak'])>.08 or r['split']>.20 or np.ptp(q)>log(1.5))
                scoreboard.append(r)
    summary('gl_motion_forecast',scoreboard)
    selected=[r for r in scoreboard if r['mode']=='mix' and r['vector']=='all' and r['noise']=='empirical']
    summary('gl_motion_spectral',selected)
def main():predict(*prepare())
if __name__=='__main__':main()

