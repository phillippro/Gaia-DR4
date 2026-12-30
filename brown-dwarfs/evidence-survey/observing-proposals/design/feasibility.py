"""Time accounting, exposure rescaling and a conservative conditional check."""
from hd import *
def integration():
    # Exposure log digitised from Kral et al. Table D.1. Treat DIT*NDIT*NEXP
    # as a nominal duration proxy. It need not equal accepted integration.
    hist=read(I/'published_positions.csv')
    log=read(I/'hd_log.csv')
    rows=[]
    for r in log:
        q=only(hist,body=r['body'],mjd=r['mjd'])
        time=math.prod(int(r[k])for k in ['dit','ndit','nexp'])
        for c in ['e','n']:
            s=float(q['err_'+c])*1000.
            rows.append(dict(**r,axis=c,t_note_s=time,historic_uas=fmt(s,1),scaled720_uas=fmt(s*np.sqrt(time/720.),2)))
    save(O/'hd_duration.csv',rows)
    for b in 'Bc':
        print('Median formal errors, original and scaled',b,[np.median([float(v[k])for v in rows if v['body']==b])for k in ('historic_uas','scaled720_uas')])
def budget():
    rows=[]
    configs={'CD':[('UT3 preset',360,1),('AO acquisition',240,1),('metrology H',130,1),('metrology K',150,1),
              ('change setting',80,1),('nod overhead',19*2+26,2),('readout',2.4,8),('H1567',300,4),('K2166',300,4)],
             'HD':[('DF acquisition',800,1),('exposure overhead',40,14),('A references and skies',16,6),
                    ('B object',30*8,3),('B sky',30*8,1),('c object',10*24,3),('c sky',10*24,1),('c dark hole all in',184,1)]}
    for key,parts in configs.items():
        for label,dt,n in parts:
            rows.append(dict(target=key,component=label,unit_s=dt,n=n,seconds=fmt(n*dt,1)))
        total=sum(dt*n for _,dt,n in parts)
        print(key,total)
        assert total<3600.
        rows.append(dict(target=key,component='TOTAL',unit_s='',n='',seconds=fmt(total,1)))
    save(O/'time.csv',rows)
def risk():
    rr=read(O/'hd_visits.csv')
    out=[]
    for label,r in [('pilot',rr[:4]),('monitor',rr[4:]),('combined',rr)]:
        t=times(r)
        d=(t-t.mean())/365.25
        count,val,weight=scale(t,'quad','edge')
        for b,c in [(60,100),(100,225)]:
            for repeats in [1,2,3]:
                for floor in ([0] if repeats==1 else [0,40]):
                    sb=np.hypot(np.sqrt(b**2-floor**2)/np.sqrt(repeats),floor)
                    sc=np.hypot(np.sqrt(c**2-floor**2)/np.sqrt(repeats),floor)
                    sd=np.hypot(sb,sc)
                    prob=lambda x:ncx2.sf(chi2.isf(.01,count),count,val*(ref_wobble(.4)/x)**2)@weight
                    out.append(dict(schedule=label,sigma_B=b,sigma_c=c,repeats=repeats,floor_uas=floor,hours=len(t)*repeats,
                        effective_B=fmt(sb),effective_c=fmt(sc),proper_motion_Bc_mas_yr=fmt(sd/1000./np.linalg.norm(d),3),
                        p_BA=fmt(prob(sb),5),p_Bc=fmt(prob(sd),5)))
    save(O/'hd_risk.csv',out)
def masks():
    # Approximate per-baseline coherence for an unresolved primary with
    # a simple 0.3 mas uniform-disc assumption, not a diameter measurement.
    from scipy.special import j1
    uv=read(O/'hd_uv.csv')
    rows=[]
    for p in ['short','paired']:
        a=[r for r in uv if r['plan']==p]
        bmax=max(float(v['longest']) for v in a)
        bmin=min(float(v['shortest']) for v in a)
        for diam in [.30,.50,1.0]:
            x=np.pi*bmax*np.deg2rad(diam/3600000.)/2.2e-6
            vis=2*j1(x)/x
            rows.append(dict(plan=p,B_min_m=bmin,B_max_m=bmax,diameter_mas=diam,min_visibility_A=fmt(vis,5),
                 max_uv_condition=fmt(max(float(v['condition']) for v in a)),correlated_KA=fmt(5.593-2.5*np.log10(vis),3)))
    save(O/'hd_ft.csv',rows)
if __name__=='__main__':
    integration();budget();risk();masks()
