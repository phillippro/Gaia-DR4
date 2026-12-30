"""Summaries of the CD−35 2722 two-object likelihood.
Only compare common data. Both velocity series have arbitrary offsets.
A different calibration or wavelength extraction replaces its counterpart.
The 10 to 800 d search is distinguished from the focused 150 to 200 d test.
"""
from robust_summary import *
import itertools
def logavg(x):return lse(x)-log(len(x))
def mix(p):
    return dict(first_loose=p*(1.-p),second_loose=p*(1.-p),both_loose=p*p,paired=(1.-p)**2)
def run():
    data=stack('spectral/two_*_*_[0-9]*.csv');assert data
    table={};modes=defaultdict(set);allcases=set()
    for r in data:
        v,c,h=r['input'],r['case'],r['law']
        j,i=map(int,(r['model'],r['rep']))
        key=v,h,c,j,i
        assert key not in table
        table[key]=r;modes[v,h,c].add((j,i));allcases.add((v,h))
    def point(v,h,c,j,i):
        # B-free controls for broad and locked share all their parameters
        # and likelihood terms with main. Long only varies an A orbit.
        if h in ['broad','locked'] and j<2:h='main'
        if h=='long' and not j%2:h='main'
        return table.get((v,h,c,j,i))
    by=defaultdict(dict);cov=[];solutions=[]
    for (v,h,c) in sorted(modes):
        for j in range(4):
            row=[point(v,h,c,j,i) for i in range(2)]
            if any(x is None for x in row):continue
            Z=floats(row,'logz');by[v,h,c][j]=Z
            x=dict(input=v,law=h,case=c,model=j,Z=logavg(Z),Z0=Z[0],Z1=Z[1],
                   maxerr=max(floats(row,'error')),spread=abs(Z[0]-Z[1]),minESS=min(floats(row,'ESS')),
                   nRVA=row[0]['included_RVA'],nRVB=0 if h in ('astro','astfocus') else 23)
            columns='mtot mb plx aw ew Ja Jb'
            if j%2:columns+=' Pa ma Ka alphaA ea'
            if j>=2:columns+=' Pb eb Kb alphaB ms frac ciB nodeB'
            for field in columns.split():
                for a in ['05','16','50','84','95']:x[field+a]=median(floats(row,field+a))
                x[field+'_disp']=max(floats(row,field+'50'))-min(floats(row,field+'50'))
            solutions.append(x)
    for (v,h) in sorted(allcases):
        for p in [.01,.1,.25,.5]:
            tag='mixture%02d'%round(100*p)
            weights=mix(p)
            for j in range(4):
                if not all(j in by[v,h,c] for c in weights):continue
                vals={c:[z+log(a) for z in by[v,h,c][j]] for c,a in weights.items()}
                tmp=[lse(list(a)) for a in zip(*vals.values())]
                by[v,h,tag][j]=tmp
                posterior={c:exp(logavg(aa)-logavg(tmp)) for c,aa in vals.items()}
                assert abs(sum(posterior.values())-1.)<1.e-8
                cov.append(dict(input=v,law=h,model=j,prior=p,Z=logavg(tmp),**posterior))
    odds=[];test=[];joined=[]
    for (v,h,c),z in sorted(by.items()):
        if len(z)<4:continue
        mean={j:logavg(y) for j,y in z.items()}
        g=gaps(mean)
        e=[gaps({j:y[i] for j,y in z.items()}) for i in range(2)]
        row=dict(input=v,law=h,case=c,max_range=max(abs(y[0]-y[1]) for y in z.values()),**g)
        row.update({'Z'+str(j):u for j,u in mean.items()})
        join(row,e,'ln_B0 ln_AB_A ln_A0 ln_mixed ln_BA',[min,max],['min','max'])
        odds.append(row)
        for x,y,lab in [('main','astfocus','velocities_focus'),('broad','astro','velocities_blind'),
             ('main','locked','half_year'),('main','broad','focus_advantage'),('main','noRVS','A_RVS'),
             ('broad','annual','annual_sensitivity'),('broad','seasons','season_sensitivity')]:
            if x!=h or len(by.get((v,y,c),{}))!=4:continue
            r=by[v,y,c];p=gaps({j:logavg(q) for j,q in r.items()})
            test.append(dict(input=v,case=c,comparison=lab,left=x,right=y,
              **{k:g[k]-p[k] for k in ('ln_B0','ln_AB_A','ln_A0','ln_mixed')}))
        for te in ('paired','noG','scans','only1','only2'):
            base=by.get((v,h,te),{})
            if len(base)==4 and c!=te:
                r=dict(input=v,law=h,case=c,against=te)
                for j,u in mean.items():r['model'+str(j)]=u-logavg(base[j])
                v0=gaps({j:logavg(q) for j,q in base.items()})
                r['change_ln_B0']=g['ln_B0']-v0['ln_B0']
                r['change_ln_AB_A']=g['ln_AB_A']-v0['ln_AB_A']
                joined.append(r)
    summary('cd_joint',odds);summary('cd_calibration',cov);summary('cd_terms',test)
    summary('cd_image_leverage',joined);summary('cd_parameters',solutions)
if __name__=='__main__':run()
