"""Dispersion and leverage checks with three external fits per system."""
from robust_summary import *
def run():
    s=stack('tables/hs_fit_*.csv')
    old=group([r for r in read('results/held_gaia_runs.csv')if r['model']=='0' and r['parallax']=='free'],'hd rep prior_mas')
    assert len(s)==195
    named={(.035,.03):'standard',(.035,.08):'high',(.035,0.):'diagonal',(.015,.02):'low',(0.,0.):'formal'}
    out=[];ref=[]
    for h,g in sorted(group(s,'hd floor J').items()):
        hd,f,j=h
        label=named[float(f),float(j)]
        assert len(g)==len(set(t['rep']for t in g))==3
        z=dict(hd=hd,noise=label,floor=f,J=j,n=g[0]['n'],nblock=g[0]['nblock'],rank=g[0]['rank'])
        for r in g:
            assert int(r['N'])==8192
            assert abs(float(r['peak'])/float(r['chi'])-float(r['frac']))<1.e-6
            assert abs(float(r['sd'])*float(r['z'])-float(r['residual']))<1.e-5
            assert float(r['trim'])<=float(r['trim1'])+.00001
            if label in ('standard','high'):
                a,=old[hd,r['rep'],j]
                for k in ['chi','peak','chi_tail','peak_tail']:
                    assert abs(float(a[k])-float(r[k]))<.0001
        join(z,g,'rank_ratio scale025 scale16 scale50 scale84 scale975 ess_mean ess_check edge shift scheck chi_tail chi_small peak_tail frac_tail single_tail block_tail trim_tail trim1_tail z residual sd best date date_group check')
        z.update(cold=int(z['chi_small_hi']<=.01),hot=int(z['chi_tail_hi']<=.01),excess=int(z['frac_tail_hi']<=.01),
             peak_consistent=int(len(set(r['best']for r in g))==1),hit=g[0]['hit'] if len(set(r['hit']for r in g))==1 else '',
             caution=int(min(z['ess_mean_lo'],z['ess_check_lo'])<100. or z['edge_hi']>.01 or z['shift_hi']>.08))
        out.append(z)
    assert len(out)==65
    for (hd,),g in sorted(group(out,'hd').items()):
        w={r['noise']:r for r in g};assert len(w)==5
        a=w['standard']
        y=dict(hd=hd,n=a['n'],hit=a['hit'],caution=a['caution'],nblock=a['nblock'],cold=a['cold'])
        for k in ['scale16','scale50','scale84','chi_tail','chi_small','frac_tail','peak_tail','single_tail','block_tail','trim_tail','trim1_tail','z','date','residual','sd']:
            y[k]=a[k+'_mid']
        for t in ['formal','low','high','diagonal']:
            for k in ['frac_tail','chi_tail','peak_tail','scale50']:
                y[t+'_'+k]=w[t][k+'_mid']
        y.update(frac_min=min(r['frac_tail_lo']for r in g),frac_max=max(r['frac_tail_hi']for r in g),ess=a['ess_mean_lo'])
        ref.append(y)
    summary('held_scale_runs',s);summary('held_scale_noise',out);summary('held_scale',ref)
if __name__=='__main__':run()
