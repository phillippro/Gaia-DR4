"""What part of the Gaia decline survives subtraction of the fitted RP blend?
Attribution is linear in count rate. Only use transits with a simultaneous RP fit.
"""
from line_response import *

def g_factor(n,lab):
    sigma={'narrow':2.,'broad':8.}.get(lab,4.)
    delta={'red':3.,'blue':-3.}.get(lab,0.)
    wave,_,op=operator()
    p=np.exp(-.5*((wave-656.46*(1+SN[n][1])-delta)/sigma)**2)
    return p@op/p.sum()

def main():
    spec=read('rp_spectra')
    rows=[];series=[];mid=[]
    for (n,lab),v in spec.groupby(['name','model']):
        if 'control' in lab:continue
        rate=g_factor(n,lab)
        v=v.sort_values('t').copy()
        v['ell']=v.line*rate
        v['G']=v.g*1000
        v['p']=v.G-v.ell
        # For the three windows summarize component medians, keeping exact closure.
        tmp=[]
        for a,b in WINDOWS:
            a1=v[v.t.between(a,b)]
            tmp.append([a1.G.median(),a1.ell.median()])
        (ga,la),_,(gb,lb)=tmp
        mid.append(dict(name=n,lab=lab,rate=rate,G1=ga,G3=gb,L1=la,L3=lb,
                        line_R=lb/la,residual_R=(gb-lb)/(ga-la),total_R=gb/ga,share_drop=(la-lb)/(ga-gb)))
        if n==HCC:
            # Never infer the day-245 feature across the 106-427 d gap.
            assert not v.t.between(107,426).any()
            continue
        idx=(v.t.diff()>1.).cumsum()
        agg=v.groupby(idx).agg(t=('t','mean'),G=('G','mean'),L=('ell','mean'),N=('tid','size'))
        rng=np.random.default_rng(20151229)
        # Perturb the visits at the measurement level, keeping the same dates and weights.
        vals=[]
        for key,err,scale in [('G','eg',1000.),('ell','el',rate)]:
            w=v.groupby(idx)[err].apply(lambda a:np.linalg.norm(a)*scale/len(a))
            if key=='G':
                emp=v.groupby(idx).G.sem().fillna(0)
                w=np.maximum(emp,w)
            vals.append(w.values)
        if lab=='reference':
            for r,eg,el in zip(agg.itertuples(),*vals):
                series.append(dict(name=n,t=r.t,G=r.G,blend=r.L,other=r.G-r.L,N=r.N,eg=eg,eblend=el))
        a,b=read('clock').query('name==@DA and source=="forced" and band=="W1"').iloc[0][['a','b']]
        for tag,tt in [('fixed',np.array([245.,430.,610.])),('rise',np.array([a,b]))]:
            x=agg.t.values
            j=np.searchsorted(x,tt)
            w=(tt-x[j-1])/(x[j]-x[j-1])
            mat=np.eye(len(agg))
            W=(1.-w[:,None])*mat[j-1]+w[:,None]*mat[j]
            samples=40000 if lab=='reference' else 1
            vG,vL=[(W@f.values)[:,None]+W@(e[:,None]*rng.normal(size=(len(agg),samples)))
                            for f,e in zip([agg.G,agg.L],vals)]
            vG[:,0]=W@agg.G;vL[:,0]=W@agg.L
            rem=vG-vL
            row=dict(name=n,lab=lab,interval=tag,rate=rate)
            for key,val in [('total',vG),('blend',vL),('other',rem)]:
                for k,t in enumerate(tt):
                    row[key+str(k+1)]=val[k,0]
                for quant,draw in [('R',val[-1]/val[0]),('D',(val[1]-val[-1])/(val[0]-val[-1]))]:
                    if tag=='rise' and quant=='D':continue
                    row[key+'_'+quant]=draw[0]
                    if samples>1:row[key+'_'+quant+'_err']=np.std(draw)
            frac=(vL[0]-vL[-1])/(vG[0]-vG[-1])
            row.update(share_drop=frac[0],share_err=np.std(frac) if samples>1 else None,
                max_eff=rem[-1,0]/rem[0,0]*((W@x**(-.6))[0]/(W@x**(-.6))[-1]))
            rows.append(row)
    save(series,'paired_rp_visits')
    z=save(rows,'partition')
    print(z.query('interval=="fixed"')[['lab','total_D','other_D','other_D_err','total_R','other_R','share_drop','share_err','max_eff']].round(4).to_string(index=False))
    print(z.query('interval=="rise"')[['lab','total_R','other_R','share_drop','share_err']].round(4).to_string(index=False))
    print(save(mid,'partition_windows').query('lab=="reference"').round(4).to_string(index=False))
if __name__=='__main__':main()
