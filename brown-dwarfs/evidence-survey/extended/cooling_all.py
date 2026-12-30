"""Temperature and Ks sensitivities to the adopted subsystem mass.
No probability model for the stellar ages or for cooling-model errors.
Cross-identify each Gaia release before looking up the infrared magnitude.
"""
from pathlib import Path
import sys,csv
P=Path(__file__).resolve().parent
sys.path.insert(0,str(P.parent/'paired'))
from cooling import grids,invert,ages,J,write,RESULT,np
from collections import defaultdict
def read(path):
    with open(path) as h:return list(csv.DictReader(h))
def source(path,key='source_id'):
    items=read(path);v={r[key]:r for r in items}
    assert len(v)==len(items)
    return v
def f(r,k):
    return float(r.get(k,'') or 'nan')
def main():
    grid=grids()
    previous=defaultdict(list);matches=defaultdict(list)
    for r in read(P/'data'/'cooling_ids.csv'):
        if r['probable_match']=='true':previous[r['source_id']].append(r)
    for r in read(P/'data'/'cooling_match.csv'):matches[r['source_id']].append(r)
    data=[];cross=[];pivot=[]
    for root in [P,P.parent/'paired']:
        astro=source(root/'data'/'gaia.csv')
        xp=source(root/'data'/('extended_xp.csv' if root==P else 'paired_xp.csv'))
        for row in read(root/'targets.csv'):
            k=row['key']
            if k in ('j0429','lsr','j0428'):continue
            sid=row['b_id'];A=astro[row['a_id']]
            if not A['parallax']:
                assert k=='g239'
                A=source(P/'input'/'perspective.csv')[row['a_id']]
            plx,ep=f(A,'parallax'),f(A,'parallax_error')
            assert plx>0
            b=xp.get(sid,{})
            T,dT=f(b,'teff_espucd'),f(b,'teff_espucd_uncertainty')
            v=previous[sid];unique=len(v)==1
            old=v[0]['dr3_source_id'] if unique else ''
            choices=matches[old];item=choices[0] if len(choices)==1 else {}
            qual=item.get('ph_qual','')
            usable=bool(item and item['number_of_mates']=='0' and item['number_of_neighbours']=='1'
                         and f(item,'angular_distance')<.4 and qual.endswith('A') and f(item,'ks_msigcom')>0)
            ks=f(item,'ks_m');mks=ks+5*np.log10(plx/100.)
            low=f(item,'ks_msigcom')
            if usable:low=np.hypot(low,5.*ep/(plx*np.log(10.)))
            o=dict(key=k,B=sid,A=row['a_id'],release_matches=len(v),dr3=old,separation_mas=v[0]['dr34_mas'] if unique else '',
              twomass=item.get('original_ext_source_id',''),ir_matches=len(choices),mates=item.get('number_of_mates',''),
              neighbours=item.get('number_of_neighbours',''),separation_arcsec=item.get('angular_distance',''),qual=qual,
              use_K=int(usable),K=ks,plx=plx,MKs=mks if usable else '',dMKs=low if usable else '',
              T=T,dT=dT,flag_T=b.get('flags_espucd',''),youth=b.get('youthindex_espucd',''))
            cross.append(o)
            if not usable and not np.isfinite(T):continue
            for label,G in grid.items():
                if not np.isfinite(T) and label!='BHAC15':continue
                for age in ages:
                    a=G[G[:,0]==age]
                    assert len(a)>=2 and (np.diff(a[:,1])>0).all()
                    z=dict(key=k,grid=label,age=age,minimum=J*a[0,1],maximum=J*a[-1,1])
                    if np.isfinite(T):
                        for q,u in [('T',T),('T_low',T-dT),('T_high',T+dT)]:
                            p=invert(a,u,2);z['n_'+q]=len(p)
                            if len(p)==1:
                                z['mass_'+q]=J*p[0][1]
                                if q=='T' and usable and label=='BHAC15':z['predicted_minus_MKs']=p[0][3]-mks
                    if usable and label=='BHAC15':
                        for q,u in [('K',mks),('K_bright',mks-low),('K_faint',mks+low),('K_each',mks+2.5*np.log10(2.))]:
                            p=invert(a,u,3);z['n_'+q]=len(p)
                            if len(p)==1:z['mass_'+q]=J*p[0][1]
                    data.append(z)
                    if label=='BHAC15' and age in (.1,.3,.5,.8,1.,2.,3.,5.,8.):
                        pivot.append({**o,**z})
    assert len(cross)==25
    originals=read(RESULT/'g210_scales.csv')
    for a in originals:
        row,=[r for r in data if r['key']=='g210' and r['grid']==a['grid'] and r['age']==float(a['age'])]
        for c,k in [('Teff','T'),('Ks','K'),('Ks_pair','K_each')]:
            if a.get('mass_'+c):assert abs(row['mass_'+k]-float(a['mass_'+c]))<1.e-6
    print('targets',len(cross),'T',sum(np.isfinite(r['T']) for r in cross),'K',sum(r['use_K'] for r in cross))
    for k in ('hd107692','hd37216','g210','lhs'):
        print(k,[(z['age'],*[int(round(z.get('mass_'+h,0))) for h in ('T','K')]) for z in pivot if z['key']==k])
    for path,rows in [('cooling_targets',cross),('cooling_grids',data),('cooling_sensitivity',pivot)]:
        write(RESULT/(path+'.csv'),[{q:('' if isinstance(v,float) and np.isnan(v) else v) for q,v in z.items()} for z in rows])
if __name__=='__main__':main()
