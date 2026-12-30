"""Keep the two HD 89744 samplers separate. Compare posterior overlap,
bridge results, and the numerical range of independently repeated integrals."""
from paired_view import *
def extract(name,folder):
    bridges=group(stack('paired/'+folder+'/bridge_*.csv'),'case')
    fits=group(stack('paired/'+folder+'/fit_*.csv'),'case')
    bs=[];fs=[]
    for c,b in bridges.items():
        assert all(x['case'].startswith('hd89744-ground-hip') for x in b)
        reps=set(x['rep'] for x in b)
        if len(reps)<2:continue
        z=fits[c]
        if len(z)!=4*len(reps) or len(b)!=len(z):continue
        assert len(set((r['j'],r['rep']) for r in z))==len(z)
        bs+=b;fs+=z
    if not fs:return []
    return analyze(bs,fs,name)
if __name__=='__main__':
    original=extract('planetary_unadapted','planetary')
    improved=extract('planetary','proposals')
    if improved:
        rows=[]
        for (c,),x in group(read('results/planetary_edges.csv'),'case').items():
            d={v['test']:v for v in x}
            q=next(r for r in improved if r['case']==c)
            for m in ['0','A','B','AB']:
                fit=next(r for r in read('results/planetary_params.csv') if r['case']==c and r['model']==m)
                assert 255.<float(fit['Pb50'])<259.
                y=dict(case=c,model=m,reps=q['reps'],nA=q['n_A'],nB=q['n_B'],nHip=q['nhip'],RVS=q['nrvs'],ground=q['nground'])
                for name in ('A0','B0','AB_A','AB_B'):
                    e=d[name];y[name]=e['BF'];y[name+'_method']=e['method']
                    y[name+'_span']=float(e['ns_hi'])-float(e['ns_lo'])
                    y[name+'_overlap']=e['min_overlap'];y[name+'_flag']=e['caution']
                    if name in ('B0','AB_A') and e['method']=='bridge':
                        for key in ('lo','hi'):y[name+'_'+key]=exp(float(e['bridge_'+key]))
                for k in 'Pb50 eb50 Kb50 mb50 incb50 alphab50 PA16 PA50 PA84 PA50_range mA16 mA50 mA84 aA50 KA50 eA50 cplanet c_in_band overlap_radial PB50 mB95 eA16 eA84 sigma_AFOE0050 N_AFOE00 drift_prior drift_gt0 slope05 slope16 slope50 slope84 slope95 c_slope16 c_slope50 c_slope84 free_slope50 chi50'.split():
                    y[k]=fit.get(k,'')
                y['logz_range']=fit['logz_range'];y['logz']=fit['logZmean']
                z=[r for r in original if r['case']==c]
                if z:
                    q0=next(r for r in read('results/planetary_unadapted_params.csv') if r['case']==c and r['model']==m)
                    y['initial_logz_range']=q0['logz_range']
                    for k in ['B0','AB_A']:y['initial_'+k]=z[0]['BF_'+k]
                rows.append(y)
        summary('hd89744',rows)
