"""Evidence and precision audit for the independent binary-reference integrals."""
from robust_summary import *
def main():
    parts=stack('indi/nullstats/*.csv')
    src=[r for r in parts if 'unconditional' in r]
    u=group(read('results/indi_survival.csv'),'case model years')
    a=group(read('results/indi_newton.csv'),'case model years')
    out=[]
    for (name,k,j,y),g in group(src,'experiment case model years').items():
        v,=u[k,j,y];r,=a[k,j,y]
        prior=float(v['prior'])
        d=dict(experiment=name,case=k,model=j,years=y,host=v['host'],prior=prior,prior_n=v['prior_n'],
            kin=v['bf'],survival=v['bf_retained'],transport=r['bf'],pilot_flag=r['low_support'])
        for (law,),sel in group(g,'law').items():
            rep=[z for z in sel if z['rep']!='mix']
            q,=[z for z in sel if z['rep']=='mix']
            f=1. if law=='ellipse' else 1./prior
            d['n']=q['n']
            d[law+'_raw']=f*float(q['unconditional'])
            d[law+'_lo']=f*min(floats(rep,'unconditional'));d[law+'_hi']=f*max(floats(rep,'unconditional'))
            d[law+'_spread']=d[law+'_hi']/d[law+'_lo']
            for b in ('n_eff_binary','peak_binary','neff','wmax','mass95','P50','good','energy','angular','n_negligible'):
                d[law+'_'+b]=q[b]
        d['control_ratio']=d['ellipse_raw']/float(v['bf'])
        d['prior_error_scale']=sqrt((1.-prior)/(prior*int(v['prior_n'])))
        d['flag']=int(d['dynamical_spread']>1.5 or d['ellipse_spread']>1.5 or abs(log(d['control_ratio']))>.22 or
            min(float(d[z+'_n_eff_binary']) for z in ['dynamical','ellipse'])<150 or
            max(float(d[z+'_peak_binary']) for z in ['dynamical','ellipse'])>.05)
        if not d['flag']:d['dynamical_bf']=d['dynamical_raw']
        out.append(d)
    summary('indi_direct_dynamics',out)
if __name__=='__main__':main()
