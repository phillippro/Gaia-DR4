"""Single-epoch ambiguity, blend warnings and calibrated short-clock search."""
from robust_summary import *
from math import hypot,cos,radians,atan2,degrees
def neighbours(cases):
    ids={r[a+'_id']:(r['key'],a.upper())for r in cases for a in 'ab'}
    env=group(read('cold/data/environment.csv'),'parent_source_id')
    ga={r['source_id']:r for r in read('cold/data/gaia_solution.csv')}
    assert set(ga)==set(ids) and {r[0] for r in env}=={i for i,v in ga.items() if v['astrometry_origin']=='gaia_source_environment'}
    rows=[]
    for (i,),g in env.items():
        k,j=ids[i]
        root,=[r for r in g if r['source_id']==ga[i]['winning_source_id_astro']]
        assert root['matched_to_parent']=='1'
        for r in g:
            if r==root:continue
            def d(v):return float(r[v])-float(root[v])
            v=d('dec')*3.6e6;u=d('ra')*3.6e6*cos(radians(float(root['dec'])))
            rows.append(dict(key=k,component=j,parent=i,primary=root['source_id'],secondary=r['source_id'],origin=r['astrometry_origin'],
                matched=r['matched'],sep_mas=hypot(u,v),PA=degrees(atan2(u,v))%360.,g1=root['phot_g_mean_mag'],g2=r['phot_g_mean_mag'],
                delta_g=d('phot_g_mean_mag'),delta_pm=hypot(d('pmra'),d('pmdec')),delta_pi=d('parallax'),pi1=root['parallax'],pi2=r['parallax']))
    summary('cold_neighbours',sorted(rows,key=lambda x:x['key']))
    return {r['key']:r for r in rows}
def classify(cases):
    near=neighbours(cases)
    ga={r['source_id']:r for r in read('cold/data/gaia_solution.csv')}
    labels={}
    for r in cases:
        k=r['key']
        z=r['alert']
        if k in near:
            w=near[k];z=(z+' Gaia lists a second image near '+w['component']+' at %.0f mas.'%w['sep_mas']).strip()
        label=('blend' if k=='w30' else 'neighbour' if k in near else 'unreliable' if r['unreliable_B']=='true' else 'qualified' if z else 'standard')
        labels[k]=dict(status=label,alert=z,environment=near.get(k,{}).get('component',''),
                origin_a=ga[r['a_id']]['astrometry_origin'],origin_b=ga[r['b_id']]['astrometry_origin'])
    return labels
def run():
    c=read('cold/targets.csv');tags=classify(c)
    b=stack('cold/recovery/bands_w*.csv')
    n=stack('cold/recovery/null_w*.csv')
    v=stack('cold/verify_*.csv')
    assert len(v)==102 and max(floats(v,'mirror'))<1.e-7
    assert len(n)==len(c)*3*4 and len(b)==len(c)*3*18
    assert min(floats(n,'n'))==8192 and min(floats(b,'n'))==2048
    grouped=group(b,'key setting')
    out=[];rows=[];catalog={}
    for (k,t),g in sorted(group(n,'key setting').items()):
        d={r['law']:r for r in g};u=d['normal']
        assert set(d)=={'normal','sign','block3','planet'}
        assert max(floats(g,'err'))<2.e-5 and (t!='solo' or float(u['bleed'])<1.e-6)
        r={x:y for x,y in u.items()if x not in ('law','p_A','p_B','p_Bonly','p_Aonly','validation_b','validation_any','false_B_normal','any99','B99')}
        r['status']=tags[k]['status']
        for label,z in d.items():
            for col in ('p_A','p_B','p_Bonly','p_Aonly','validation_b','validation_any','false_B_normal'):r[label+'_'+col]=z[col]
        r.update(cut=max(float(d[x]['any99'])for x in ('normal','sign','block3')),
             bcut=max(floats(g,'B99')),either=int(max(float(u[x])for x in ('dA','dB'))>max(float(d[x]['any99'])for x in ('normal','sign','block3'))))
        r['pass_B']=int(float(u['dB'])>r['bcut'])
        r['normal_p_adjust']=min(1.,34.*float(u['p_Bonly']))
        data=group(grouped[k,t],'lo')
        assert len(data)==3
        for (lo,),z in sorted(data.items(),key=lambda x:float(x[0][0])):
            assert len(z)==6 and len(set(x['q']for x in z))==6
            for x in z:
                assert abs(float(x['threshold'])-r['cut'])<1e-6 and abs(float(x['b_threshold'])-r['bcut'])<1e-6
                tag='1MJ' if abs(float(x['m'])-1.)<1.e-9 else 'f'+str(round(float(x['q'])*1000))
                assert tag in ('1MJ','f3','f10','f30','f100','f200')
                x.update(label=tag,status=r['status'],recover=round(float(x['period'])*int(x['n'])),wrong=round(float(x['wrong_B'])*int(x['n'])))
                rows.append(x)
        def main(tag):return [a for a in grouped[k,t] if a['label']==tag]
        for tag in ('1MJ','f100','f200'):
            for col in ('period','forced_B','forced_host','planet_period','wrong_B','sign_period'):
                r['max_'+tag+'_'+col]=max(floats(main(tag),col))
        out.append(r);catalog[k,t]=r
    summary('cold_detection',out);summary('cold_injections',rows)
    stats=[]
    for (mode,),g in sorted(group(out,'setting').items()):
        for law in ('normal','sign','block3','planet'):
            v=law+'_p_Bonly';low=min(g,key=lambda x:float(x[v]))
            stats.append(dict(setting=mode,control=law,n=len(g),p_min_key=low['key'],p_min=low[v],adjusted=min(1.,34.*float(low[v])),
                 n01=sum(x<.01 for x in floats(g,v)),n05=sum(x<.05 for x in floats(g,v)),
                 FPR=median(floats(g,law+'_validation_b')),peakFPR=max(floats(g,law+'_validation_b')),
                 passB=sum(int(x['pass_B']) for x in g),either=sum(int(x['either'])for x in g)))
        print(mode,len(g),[(col,round(max(floats(g,col)),5),max(g,key=lambda r:float(r[col]))['key'])for col in
                ('max_1MJ_period','max_f100_period','max_f200_period','max_1MJ_wrong_B')])
    summary('cold_calibration',stats)
if __name__=='__main__':run()
