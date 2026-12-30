"""Independent checks for the restored-frame J1316 experiment.

Keep the months in which the discovery sample contributes nothing
separate from the original six well-covered and one partial event.
These are tests of a selected timing with shared calibration. Do not
use their ranks to calibrate a search over unknown periods.
"""
from ground_view import *
from math import isclose
import sys
W14=.15187162320646355
P14=14.32655645580973
E14=1721.735486794152
PARTS={
    'new':(1,62,63,64,65),
    'middle':(62,63,64,65),
    'high_full':(1,62,63),
    'old':(0,13,14,113,115,116),
    'seen':(0,13,14,113,114,115,116),
    'without76':(0,1,13,14,62,63,64,65,113,114),
    'all':(0,1,13,14,62,63,64,65,113,114,115,116),
    'late':(113,114,115,116),
    'early':(0,1,13,14)}
def check_equal(a,b,t=1.e-6):
    assert isclose(float(a),float(b),abs_tol=t,rel_tol=t),(a,b)
def receipt():
    x=rows('reopen/status_*.csv',6)
    z=rows('reopen/fit_*.csv',6)
    y=rows('reopen/mask_*.csv',6)
    unique(x,'sector');unique(z,'sector model');unique(y,'sector name cycle')
    assert len(z)==42
    for k in ('flux_check','error_check','max_leakage','outside','error_raw','raw_response'):check(x,k,1.e-6)
    check(x,'small_check',5.e-4);check(x,'clock',.02)
    check(z,'error',1.e-5)
    mask=[];ids=[]
    for r in x:
        s=r['sector'];p=F/'reopen'/f'use_{s}.npz'
        assert len(r['sha256'])==64 and n(r,'n')==n(r,'kept')+n(r,'new')
        with np.load(p)as f,np.load(F/'light'/f'flux_w33_{s}_full.npz')as b:
            t=f['t'];dt=float(f['dt']);o=f['original'];prior=b['keep']
            assert len(t)==len(o)==int(r['n'])and sum(o)==n(r,'kept') and np.all(~o|prior)
            h=((t-E14+P14/2.)%P14-P14/2.)
            q=abs(h)<.5*(W14+dt)
            assert np.all(o[q]==prior[q]) and not any(f['quiet'][q])
            r['discovery_keep']=int(prior.sum())
            r['removed_before_local']=sum(prior&~o)
            r['nearest_removed_days']=min(abs(h[prior&~o]),default='')
            for m in y:
                if m['sector']!=s or m['name']!='box':continue
                k=int(m['cycle']);ids.append(k)
                u=t-n(m,'centre')
                check_equal(n(m,'centre'),E14+k*P14,1.e-10)
                sel=abs(u)<W14/2.
                assert sum(sel)==n(m,'n')and sum(sel&prior)==n(m,'old')
                a=np.clip((.5*(W14+dt)-abs(u))/dt,0.,1.)
                first=a@prior*dt/W14
                assert (first==0.)==(k in PARTS['new'])
                mask.append(dict(**m,dt=dt,discovery=first,coverage_total=a.sum()*dt/W14,
                     all_overlap=sum(a>0.),old_overlap=sum(prior&(a>0.)),added=sum((~prior)&(a>0.))))
    assert sorted(ids)==list(PARTS['all'])
    output('reopened_frames',x)
    output('reopened_projection',z)
    output('reopened_timing',mask)
    print('frames',sum(int(r['n'])for r in x),'added',sum(int(r['n'])-int(r['discovery_keep'])for r in x))
def independent():
    x=rows('reopen/holdSky/events_*.csv',36)
    unique(x,'sector mode baseline shape site condition cycle')
    assert len(x)==36*2*2*4*13,len(x)
    mask=by(rd(S/'results/reopened_timing.csv'),'cycle')
    check(x,'injection',2.e-5)
    for r in x:
        m,=mask[r['cycle'],]
        for k,j in [('used','coverage_total'),('discovery','discovery'),('frames','all_overlap'),('old','old_overlap')]:
            check_equal(r[k],m[j])
        check_equal(n(r,'loss')+n(r,'median')+n(r,'subtracted'),n(r,'raw'))
        check_equal(n(r,'sigma'),max(n(r,'white'),n(r,'control_rms')))
        check_equal(n(r,'snr')*n(r,'sigma'),n(r,'loss'))
        assert n(r,'sigma')>0. and n(r,'controls')>55 and 0<=n(r,'tail')<=1.
    out=[]
    for lab,g in grouped(x,'mode baseline shape site condition'):
        assert len(g)==12
        for k,cy in PARTS.items():
            h=[dict(**p,error=p['sigma'])for p in g if int(p['cycle'])in cy]
            assert len(h)==len(cy)
            a=summary(h)
            b=dict(**lab,group=k,**a,z=a['depth']/a['error'],z_sector=a['depth']/a['within_sector'])
            w=[summary([r for r in h if r['sector']!=s])for s in set(r['sector']for r in h)]
            b.update(min_drop=min(u['depth'] for u in w),max_drop=max(u['depth'] for u in w),
                min_z=min(u['depth']/u['error'] for u in w),max_z=max(u['depth']/u['error']for u in w))
            out.append(b)
    output('reopened_events',x);output('reopened_summary',out)
def timing():
    z=rows('reopen/clockSky/results_*.csv',12)
    x=rows('reopen/clockSky/predict_*.csv',12)
    v=rows('reopen/clockSky/verification_*.csv',12)
    assert len(v)==12*12*4 and len(z)==12*2*9*4*8 and len(x)==12*10*8*2*5
    unique(z,'mode base shape rule channel group')
    unique(x,'mode base clock request training testing channel')
    unique(v,'mode base cycle shape')
    xx=by([r for r in rd(S/'results/reopened_events.csv')if r['condition']=='raw'and r['site']=='B'],
        'mode baseline cycle shape')
    for r in v:
        t,=xx[r['mode'],r['base'],r['cycle'],r['shape']]
        check_equal(r['raw'],t['raw'])
        check_equal(n(r,'loss')+n(r,'mu')*n(t,'transfer'),r['raw'])
        check_equal(n(r,'error'),n(r,'rms')*n(t,'transfer'))
        assert int(r['offsets'])>=25
    B=by(v,'mode base shape')
    for r in z:
        check_equal(n(r,'loss')/n(r,'err'),r['z'])
        g=PARTS[r['group']]
        assert int(r['n'])==32767 and int(r['cycles'])==len(g)and int(r['signs'])==2**int(r['sectors'])
        assert 0.<n(r,'fixed')<=n(r,'profile')<=n(r,'any_site')<=1.
        cnt=n(r,'sign_tail')*n(r,'signs')
        assert 1<=cnt<=n(r,'signs')and cnt==round(cnt)
        if r['channel']=='B':
            y=[m for m in B[r['mode'],r['base'],r['shape']]if int(m['cycle'])in g]
            a=summary(y);check_equal(r['loss'],a['depth']);check_equal(r['err'],a['error'])
    zd=by([r for r in z if r['rule']=='all'],'mode base shape channel group')
    for r in x:
        train,test=r['training'],r['testing']
        assert not set(PARTS[train])&set(PARTS[test])
        assert n(r,'n_test')==len(PARTS[test]) and 0<n(r,'used')<=n(r,'n_test')
        a=n(r,'train_loss')
        check_equal((2.*a*n(r,'loss')-a*a)/n(r,'error')**2,n(r,'gain'))
        if r['clock']=='nominal':
            pre=(r['mode'],r['base'],r['shape'],r['channel'])
            tr,=zd[pre+(train,)];te,=zd[pre+(test,)]
            check_equal(r['train_loss'],max(0.,n(tr,'loss')));check_equal(r['train_sd'],tr['err'])
            check_equal(r['loss'],te['loss']);check_equal(r['error'],te['err'])
    output('reopened_ranks',z);output('reopened_predictions',x);output('reopened_check',v)
if __name__=='__main__':
    methods=dict(receipt=receipt,independent=independent,timing=timing)
    for key in sys.argv[1:] or methods:methods[key]()
