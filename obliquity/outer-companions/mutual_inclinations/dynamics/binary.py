"""Projected binary displacement and velocity angle. No radial velocity inputs."""
from neighbors import offset
from physics import *
from scipy.stats import spearmanr, mannwhitneyu

def frame(u):
    a,b=np.deg2rad([num(u[k]) for k in ('ra','dec')])
    return np.array([[-np.sin(a),np.cos(a),0.],[-np.sin(b)*np.cos(a),-np.sin(b)*np.sin(a),np.cos(b)]])
def cov(u):
    a,b,r=(num(u[k]) for k in ('pmra_error','pmdec_error','pmra_pmdec_corr'))
    return np.array([[a*a,r*a*b],[r*a*b,b*b]])
def gamma(y):
    # First axis along angular separation, second across it. Fold to [0,90].
    return np.rad2deg(np.arctan2(abs(y[...,1]),abs(y[...,0])))
def run():
    pair=[r for r in read(HERE/'neighbors.csv') if int(r['possible_comover'])]
    V=by(HERE/'motion_inputs.csv','source_id'); assert len(V)==2*len(pair)
    G=by(EPOCH/'gaia_hosts.csv'); A=by(HERE/'host_limits.csv')
    out=[];tracks={}
    rng=np.random.default_rng(281220261)
    for p in pair:
        h=p['host']; g=G[h];a=A[h]
        if p['main_catalog_astrometry']=='0':continue
        u=V[p['host_id']];v=V[p['neighbor']]
        theta,vec=offset(u,v);t=theta/206264.806
        rot=np.array([vec,[-vec[1],vec[0]]])
        # Project both sky velocity vectors on the primary's local basis.
        T=frame(u)@frame(v).T
        mu=lambda x:np.array([num(x[k]) for k in ('pmra','pmdec')])
        dv=rot@(T@mu(v)-mu(u))
        ds=np.linalg.norm(dv)
        sep=num(p['s_at_host_AU']);d=num(g['dist_pc']);ms=num(g['star_msun'])
        # Test extra uncertainty of 50 km/s in common radial velocity, one
        # projected separation of depth plus a 0.04 mas/yr per-axis floor.
        m=rot@mu(u)
        extra=np.diag([(50*t*1000./4.74047/d)**2,0.])+t*t*np.outer(m,m)+np.eye(2)*.04**2
        C=rot@(cov(u)+T@cov(v)@T.T)@rot.T+extra
        snr=ds/np.sqrt(np.linalg.eigvalsh(C)[-1])
        speed=ds*4.74047*d/1000.
        # Reference speed for two equal-mass stars at the projected separation.
        v0=29.7847*np.sqrt(2*ms/sep)
        ge=gamma(dv)
        mp=max(num(u['ipd_frac_multi_peak']),num(v['ipd_frac_multi_peak']))
        good=max(num(u['ruwe']),num(v['ruwe']))<1.4 and mp<=5 and speed/v0<np.sqrt(2) and not int(a['motion_flag'])
        N=16000
        draws=rng.multivariate_normal(dv,C,N)
        tracks[h]=(abs(wrap(num(a['abs_lambda'])+rng.normal(size=N)*num(a['lambda_error']))),gamma(draws))
        q=np.quantile(tracks[h][1],[.16,.5,.84])
        out.append(dict(host=h,host_id=p['host_id'],neighbor=p['neighbor'],abs_lambda=num(a['abs_lambda']),
                  projected_au=sep,pa_motion_along_masyr=dv[0],pa_motion_across_masyr=dv[1],
                  gamma_folded_deg=ge,gamma16=q[0],gamma50=q[1],gamma84=q[2],snr_min=snr,
                  dv_kms=speed,ratio_to_equal_mass_circular=speed/v0,quality=int(good),
                  close_giant=int(num(g['period_d'])<10 and num(g['radius_in_rj'])*11.21>4)))
    save('binary_angles.csv',out);assert len(out)==len(tracks)
    sums=[]
    for label,mask in [('catalogue',lambda r:True),('snr3',lambda r:r['snr_min']>=3),
       ('quality_snr3',lambda r:r['snr_min']>=3 and r['quality']),
       ('quality_snr5',lambda r:r['snr_min']>=5 and r['quality']),
       ('giants_snr3',lambda r:r['snr_min']>=3 and r['close_giant'] and r['quality'])]:
        s=[r for r in out if mask(r)]
        x=np.array([r['abs_lambda'] for r in s]);y=np.array([r['gamma_folded_deg'] for r in s])
        X,Y=np.transpose(np.array([tracks[r['host']]for r in s]),(1,2,0))
        r=test(x,y)
        assert np.isclose(r['rho'],spearmanr(x,y)[0])
        lo=y[x<=30];hi=y[x>30]
        changes=[spearmanr(np.delete(x,i),np.delete(y,i))[0] for i in range(len(x))]
        entry=dict(group=label,**r,larger_angle=len(hi),median_gamma_high=np.median(hi),
                    median_gamma_low=np.median(lo),mannwhitney_p=mannwhitneyu(hi,lo,alternative='two-sided')[1],
                    min_loo=min(changes),max_loo=max(changes),**summarize(lorho(X,Y)),hosts=' | '.join(r['host'] for r in s))
        sums.append(entry)
        print(label,r,len(hi),len(lo),np.median(hi),np.median(lo),entry['q025'],entry['q975'])
    save('binary_tests.csv',sums)
if __name__=='__main__':run()
