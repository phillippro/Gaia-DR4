"""Cross-validated Gaia static-source checks for HD 164507 B."""
from window_view import *
def summarize():
    f=stack(W+'litFull/profiles*.csv')
    h=stack(W+'litFine/profiles*.csv')
    assert len(h)==8*18 and len(f)==len(h)*13
    assert len(group(f,'model split scale range law subset'))==len(f)
    assert len(group(h,'model scale range law'))==len(h)
    assert all(float(r['verify'])<1.e-6 and float(r['rule'])<.003 for r in f+h)
    a=group([r for r in f if r['split']=='full'],'model scale range law')
    base=[]
    for t in h:
        r,=a[tuple(t[k]for k in ('model','scale','range','law'))]
        assert int(r['steps'])==64 and int(t['steps'])==128
        y=dict(t)
        y['log_change']=float(t['ln'])-float(r['ln'])
        y['peak_change']=float(t['logpeak'])-float(r['logpeak'])
        base.append(y)
    by=[]
    for k,g in labels(base,'model scale range'):
        u={v['law']:v for v in g};assert len(u)==3
        t=dict(**k,**{v+'_ln':q['ln']for v,q in u.items()})
        t['common_bg']=float(t['common_ln'])-float(t['background_ln'])
        t['common_primary']=float(t['common_ln'])-float(t['primary_ln'])
        t['worst_grid']=max(abs(x['log_change'])for x in g)
        by.append(t)
    cv=[]
    for ix,g in labels([r for r in f if r['split']!='full'],'model split scale range law'):
        u={v['subset']:v for v in g};assert len(u)==3
        a,b=ix['split'].split('-')
        left,right,both=u[a],u[b],u['joined']
        t=dict(**ix,lhs=a,rhs=b)
        for k in ('visits','ln','sep','pa','E','N','f','prediction','within_200','within_330'):
            t['a_'+k]=left[k];t['b_'+k]=right[k]
        for k in ('visits','ln','sep','pa','E','N','f','coherence','between','within_200','within_330'):
            t[k]=both[k]
        assert int(t['visits'])==int(t['a_visits'])+int(t['b_visits'])
        assert abs(float(t['a_prediction'])-float(t['ln'])+float(t['b_ln']))<1.e-7
        assert abs(float(t['b_prediction'])-float(t['ln'])+float(t['a_ln']))<1.e-7
        assert abs(float(t['coherence'])-float(t['ln'])+float(t['a_ln'])+float(t['b_ln']))<1.e-7
        t['both_predict']=int(min(float(t['a_prediction']),float(t['b_prediction']))>0.)
        t['same_pixel']=int(float(t['between'])<58.95)
        t['split_kind']='detector' if ix['split']=='first-last'else 'epoch'
        cv.append(t)
    assert len(cv)==576
    summary('hd164507_location',base)
    summary('hd164507_motion_hypotheses',by)
    summary('hd164507_location_tests',cv)
if __name__=='__main__':summarize()
