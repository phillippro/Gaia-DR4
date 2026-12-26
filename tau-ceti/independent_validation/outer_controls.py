"""Fixed external ephemerides and independent flags in the extra colour sample."""
from study import *
from outer_archive import outer_stars,D
from companion_checks import orbit_record
from positive import held

def entries(hip):
    for row in table('sb_orbits',D).query('match_hip==@hip').itertuples():
        yield 'SB9',row.Ref,row.Per,row.e,row.T0,row.Grade
    h=table('visual_orbits',D).query('hip_id==@hip').drop_duplicates(['P','Punit'])
    for row in h.itertuples():
        period=float(row.P)*{'y':Y,'d':1.,'h':1/24}[str(row.Punit).strip()]
        yield 'ORB6',row.REF,period,0.,np.nan,row.G
def flags():
    a=table('outer_roster')
    cache=[]
    for key in meta('adql',D):
        f=pd.read_csv(D/(key+'.csv'),dtype={'source_id':str,'solution_id':str,'flags':str})
        assert set(f.source_id)<=set(a.source_id)
        if not len(f):continue
        keep=['source_id','solution_id','solution_type','period','period_error','semi_major_axis',
          'semi_major_axis_error','eccentricity','significance','flags','semi_amplitude_primary','number_of_pairs']
        cache.append(f[[c for c in keep if c in f]].assign(product=key))
    d=pd.concat(cache,ignore_index=True)
    d=d.merge(a[['source_id','hip_id','HD','side','tier','status']],on='source_id',validate='many_to_one')
    store_table('outer_dr4_flags',d)
    print('DR4 overlaps',d.source_id.nunique(),d.query("status=='included'").source_id.nunique(),'included')
    return d
def run():
    f=flags()
    rows=[]
    for s in outer_stars():
        for kind,ref,period,e,ep,grade in entries(s.hip):
            assert period>0 and 0<=e<1
            a=wave(s.a,period)[0]
            X=s.X
            specs=[('circular',a)]
            if e>0:
                assert np.isfinite(ep)
                specs.append(('ephemeris',kepler(s.a,period,e,ep)))
            for key,A in specs:
                for m,method in enumerate(METHODS):
                    for model in ['raw','old','visits']:
                        row=orbit_record(s,method,m,model,X,A,None,ref,period,kind)
                        span=np.ptp(s.a.year_offset.values)*Y
                        y=s.y[:,m]-s.corr(coefs(m,model)[0])
                        e0=held(s,m,y,X);e1=held(s,m,y,np.c_[X,A])
                        gain=[np.sum((e0**2-e1**2)[s.g==j]) for j in np.unique(s.g)]
                        row.update(form=key,e=e if key=='ephemeris' else 0.,epoch=ep if key=='ephemeris' else np.nan,
                                   grade=grade,side=s.st.split,span=span,long_period=period>2*span,
                                   external_default=(key=='ephemeris' or e==0),groups=len(gain),
                                   better_groups=int(np.sum(np.array(gain)>0)),dr4_flag=s.sid in set(f.source_id))
                        rows.append(row)
    z=pd.DataFrame(rows)
    store_table('outer_companions',z)
    b=z.query("method=='median' and model=='visits' and external_default and not long_period")
    print('Independent systems',b.hip_id.nunique(),len(b),'estimates')
    print(b[['hip_id','kind','days','e','base','cv4','gain4','better_groups','groups']].round(3).to_string(index=False))
    clean=table('outer_roster').query("status=='included'").copy()
    clean['flag_DR4']=clean.source_id.isin(f.source_id)
    store_table('outer_flag_counts',clean.groupby(['side','tier','flag_DR4']).size().reset_index(name='n'))
if __name__=='__main__':run()

