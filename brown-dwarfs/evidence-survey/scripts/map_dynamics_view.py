"""Interacting trajectories relative to the same full-field Kepler fits.

All direct ratios here are importance corrections. The identity estimate
is a diagnostic and must approach one. No self-normalization by that
estimate can restore missing support.
"""
from robust_summary import *
from field_companion_view import estimates
def run():
    paths=group(read('results/map_routes.csv'),'key case rep')
    runs=[t for t in stack('tables/idyn_*csv') if t['trial']=='0' and not t['tag'].startswith('test')]
    for r in runs:
        assert int(r['n'])==int(r['valid'])+int(r['outside'])+int(r['encounter'])
        assert float(r['interp'])<1.e-5 and float(r['original'])<1.e-5
    s=[];z=[];comp=[]
    for k,g in sorted(group(runs,'key case model').items()):
        if len(g)<3:continue
        assert len(set(r['rep'] for r in g))==len(g)
        a=dict(key=k[0],case=k[1],model=k[2],hd=g[0]['hd'],host=g[0]['host'],reps=len(g),N=g[0]['n'])
        join(a,g,'identity delta parent_eff parent_peak se eps interp original valid outside encounter')
        join(a,g,'change_B_mas50 change_B_mas95 change_c_mas50 change_c_mas95 scan_mas95 RV_mps95 delta_image50 delta_astr50 delta_rv50 B_m50 B_m95 B_p50 B_alpha95 focus near277')
        a['weak']=int(a['parent_eff_lo']<100 or a['parent_peak_hi']>.05 or
            a['identity_hi']>1.1 or a['identity_lo']<.9 or a['delta_hi']-a['delta_lo']>.4 or a['se_hi']>.1)
        s.append(a)
    for k,t in sorted(group(runs,'key case rep').items()):
        if len(t)!=4 or k not in paths:continue
        f=sorted(t,key=lambda r:int(r['model']))
        assert [int(r['model']) for r in f]==list(range(4))
        p,=paths[k]
        d=floats(f,'delta')
        x=estimates(p,d);y=estimates(p,[a-log(b) for a,b in zip(d,floats(f,'identity'))])
        comp.append(dict(key=k[0],case=k[1],rep=k[2],hd=t[0]['hd'],**x,
            control_B0=y['B0'],control_AB_A=y['AB_A'],min_eff=min(floats(f,'parent_eff')),
            peak=max(floats(f,'parent_peak')),norm_err=max(abs(v-1.) for v in floats(f,'identity'))))
    for k,t in sorted(group(comp,'key case').items()):
        if len(t)<3:continue
        subset=[u for u in s if (u['key'],u['case'])==k]
        assert len(subset)==4
        r=dict(key=k[0],case=k[1],hd=t[0]['hd'],nrep=len(t),weak=max(u['weak'] for u in subset))
        join(r,t,'A0 B0 AB_A mixture low high control_B0 control_AB_A delta_A delta_B delta_AB_A min_eff peak norm_err')
        z.append(r)
        print(r['key'],*(round(r[k],4) for k in ('B0_mid','AB_A_mid','norm_err_hi','min_eff_lo','weak')))
    summary('interactions_models',s);summary('interactions_runs',comp);summary('interactions_sky',z)
if __name__=='__main__':run()
