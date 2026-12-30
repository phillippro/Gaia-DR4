"""Combine velocity-factor tests with equal prior odds on Gl 229 A.

Use the marginal likelihood of A for each full hypothesis and sum across
independent repeats on the likelihood scale. 'conditional' is the change
in odds from adding back a component of a velocity measurement. 'contrast'
retains all seven differences and drops all common velocities. Only odds
on identical data may be compared. These are importance deletions, not
seven new fits.
"""
from robust_summary import *
def run():
    data=stack('gl229/phases_all_bary/velocity_factors_*_8.csv')
    assert len(data)==8*3*308
    assert max(floats(data,'dense'))<1.e-6 and max(floats(data,'referr'))<.0025
    out=[];o={};runs={};base={}
    for (noise,kind,idx),rows in sorted(group(data,'noise kind group').items()):
        for mode in ('0','1','mix'):
            g=[x for x in rows if mode=='mix' or x['m']==mode]
            x=dict(noise=noise,kind=kind,group=idx,A=mode)
            Z=[];E={};seeds=[]
            for key in ['null','gap','triple']:
                u=[v for v in g if v['key']==key]
                assert len(u)==4*(1+(mode=='mix'))
                norm=lambda h:lse([float(v['ln'])+float(v['baseZ']) for v in h])-log(len(h))
                z=norm(u);Z.append(z)
                seeds.append([norm([v for v in u if v['rep']==str(j)]) for j in range(4)])
                p=[exp(float(v['baseZ'])+float(v['ln'])-log(len(u))-z) for v in u]
                assert abs(sum(p)-1.)<1.e-8
                x[key+'_ess']=1./sum(w*w/float(v['ess_outer']) for w,v in zip(p,u))
                x[key+'_peak']=max(w*float(v['top']) for w,v in zip(p,u))
                x[key+'_maxseed']=max(p);x[key+'_minESS']=min(floats(u,'ess_outer'))
                x[key+'_ln']=z
            for i,j,k in [(1,0,'gap'),(2,0,'triple'),(2,1,'motion')]:
                x['ln_'+k]=Z[i]-Z[j];x['BF_'+k]=exp(Z[i]-Z[j])
                b=[q-p for p,q in zip(seeds[j],seeds[i])]
                x[k+'_min']=exp(min(b));x[k+'_max']=exp(max(b))
                if k=='motion':
                    runs[mode,noise,kind,idx]=b
                    x['caution']=int(min(x['gap_ess'],x['triple_ess'])<100. or max(x['gap_peak'],x['triple_peak'])>.04 or
                       max(b)-min(b)>.6 or max(x['gap_maxseed'],x['triple_maxseed'])>.55)
            out.append(x);o[mode,noise,kind,idx]=x
            if kind=='all':base[mode,noise]=x
    dates=read('gl229/clock_rv.csv')
    for (mode,noise,kind,idx),x in o.items():
        s=base[mode,noise]
        for v in ['gap','triple','motion']:
            x['conditional_'+v]=exp(s['ln_'+v]-x['ln_'+v])
        b=[q-p for p,q in zip(runs[mode,noise,kind,idx],runs[mode,noise,'all','all'])]
        x['conditional_min']=exp(min(b));x['conditional_max']=exp(max(b))
        x['conditional_flag']=max(s['caution'],x['caution'],int(max(b)-min(b)>.45))
        if idx.isnumeric():x['barycentric_MJD']=' '.join(dates[int(i)]['bary'] for i in idx)
    for v in read('results/gl_motion.csv'):
        if (v['it'],v['kind'],v['prior'])!=('8','base','positive'):continue
        if (v['mode'],v['variant']) not in base:continue
        for key in ['motion','Gap0','triple0']:
            assert abs(base[v['mode'],v['variant']]['ln_'+key.lower().strip('0')]-float(v['ln_'+key]))<.004
    summary('gl_velocity_components',out)
    summary('gl_velocity_noise',[s for s in out if s['kind']=='all'])
    for n in ['shared0','shared300','half300']:
        for t in ('all','contrast','common','both'):
            print(n,t,' '.join('%s=%.3f%s'%(s['group'],s['BF_motion'],'*' if s['caution'] else '') for s in out if
                s['noise']==n and s['A']=='mix' and s['kind']==t))
if __name__=='__main__':run()
