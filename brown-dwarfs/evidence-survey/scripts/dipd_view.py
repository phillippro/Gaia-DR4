"""Diagnostics for the two-position Gaia fit to SCR 0838−5855.
Compare reductions of the same observed windows, keeping the photometric
and image processing diagnostics out of the likelihood.
"""
from paired_view import *
from wide_profile_view import unique
def main():
    tests=[];v=stack('extended/dipd_verify*csv')
    for m,t in [('local',read('extended/dipd_mac.csv')),('cluster',read('extended/dipd_pi.csv')),('posterior',v)]:
        n=2 if m=='posterior' else 1
        assert len(t)==52*n and len(unique(t,'case model rep'))==len(t)
        assert max(floats(t,'error'))<5.e-5
        tests.append(dict(source=m,n=sum(floats(t,'n')),max_error=max(floats(t,'error'))))
    summary('dipd_checks',tests)
    fitted=stack('extended/dipd/fit_*csv')
    bridges=stack('extended/dipd/bridge_*csv')
    assert len(fitted)==len(bridges)==104
    counts=read('extended/windows/scr83_combined.csv')
    assert len(counts)==60
    freq={key:sum(x[key]==value for x in counts) for key,value in [('inner','1'),('repeatable','1'),('variants','4')]}
    cases=analyze(bridges,fitted,'dipd')
    values=unique(read('results/dipd_params.csv'),'case model')
    assert len(cases)==13
    out=[]
    for x in sorted(cases,key=lambda r:r['case']):
        c=x['case'];a=values[c,'0'];b=values[c,'B'];d=values[c,'AB']
        s=set(c.split('-'));n=60
        for mode,tag in [('both','variants'),('inner','inner'),('agree','repeatable')]:
            if mode in s:n=freq[tag]
        assert int(a['n_B'])==int(a['paired'])==n and int(a['n_A'])==62
        y=dict(case=c,n=n,A0=x['BF_A0'],B0=x['BF_B0'],AB_A=x['BF_AB_A'],AB_B=x['BF_AB_B'],
             mix=x['BF_mix'],closure=x['closure_selected'],moon_flag=x['caution_B'],
             star_flag=int(x['flag_A0'] or abs(x['closure_selected'])>.5))
        for k in 'rho05 rho50 rho95 rhoPos sA50 sB50 pi50 MA50 MB05 MB50 MB95 B_lt80 Pwide50 Pedge'.split():
            y[k]=a.get(k,'')
        for k in 'mB95 PB50 aB95 fracB95'.split():
            y[k]=b[k];y['both_'+k]=d[k]
        out.append(y)
    summary('dipd_summary',out)
    for y in out:
        print(y['case'],y['n'],*[round(float(y[k]),3) for k in 'rho50 sB50 MB50 B0 AB_A mix moon_flag'.split()])
if __name__=='__main__':main()
