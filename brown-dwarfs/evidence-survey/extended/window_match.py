"""Identify observations whose Gaia A and B epoch_image products use
exactly the same pixel data. Such data can only enter a fit once.
"""
from image_sources import *
from collections import Counter
def load(root,sid,kind):
    _,a=table(root/(sid+'_EPOCH_'+kind+'.votable'))
    r={int(x['transit_id']):x for x in a}
    assert len(r)==len(a) and all(x['source_id']==int(sid) for x in r.values())
    return r
def pair(root,k,a,b):
    m=[]
    for s in (a,b):
        f=F/(k+'_'+s['body']+'_scans.csv')
        m.append({int(x['transit']):x for x in read(f)})
    A,B=m
    x,y=[load(root,s['source_id'],'IMAGE') for s in (a,b)]
    overlap=sorted(set(x)&set(y))
    rows=[];ccd=[]
    co=sorted(set(A)&set(B))
    closest=[min(abs(float(u['t'])-float(v['t'])) for u in A.values())*86400. for v in B.values()]
    if k=='scr83':
        pa,pb=[load(root,s['source_id'],'ASTROMETRY') for s in (a,b)]
    for tid in overlap:
        t,v=x[tid],y[tid]
        aa,bb=[values(c,'af19_samples') for c in (t,v)]
        same=aa.shape==bb.shape and np.allclose(aa,bb,equal_nan=True,atol=0.,rtol=0.) and np.isfinite(aa).sum()>=12
        r=dict(key=k,transit=tid,inA=int(tid in A),inB=int(tid in B),nA=len(aa),nB=len(bb),
            identical=int(same),nfinite=int(np.isfinite(aa).sum()),classA=int(t['g_class']),classB=int(v['g_class']))
        rows.append(r)
        if k!='scr83' or not same:continue
        r['astroA']=int(tid in pa);r['astroB']=int(tid in pb)
        if tid not in pa or tid not in pb:continue
        g,h=pa[tid],pb[tid]
        pos=values(v,'sample_pos_al');unit=values(v,'sample_size_al')
        n=values(v,'n_samp_al').astype(int);w=values(v,'n_samp_ac').astype(int)
        assert np.all(n==values(t,'n_samp_al')) and np.all(w==values(t,'n_samp_ac'))
        limits=np.r_[0,np.cumsum((n*w)[1:])]
        for i in range(2,10):
            if n[i]!=18 or w[i]!=1 or not 58.8<unit[i]<59.:continue
            d=aa[limits[i-1]:limits[i]]
            if len(d)!=18 or np.any(~np.isfinite(d)) or np.min(d)<0:continue
            q=dict(transit=tid,j=i,day=B.get(tid,A.get(tid,{})).get('day',''),row=int(v['ccd_row']),peak=int(np.argmax(d)),unit=unit[i],
                 proj=pos[i]-values(t,'sample_pos_al')[i],selected=int(tid in B and tid in A))
            for ch,obs,im in [('A',g,t),('B',h,v)]:
                q['c'+ch]=(values(obs,'centroid_pos_al')[i]-values(im,'sample_pos_al')[i])/unit[i]
                q['e'+ch]=values(obs,'centroid_pos_error_al')[i]
                q['use'+ch]=int(values(obs,'used_by_agis_al')[i]==1.)
                q['f'+ch]=int(values(obs,'ccd_proc_flags')[i])&65535
                q['t'+ch]=values(obs,'obs_time_tcb')[i]/8.64e13
                q['angle'+ch]=values(obs,'scan_pos_angle')[i]
            q['sep']=(q['cB']-q['cA'])*unit[i]
            q.update({'s'+str(l):v for l,v in enumerate(d)})
            ccd.append(q)
    g0=dict(key=k,sidA=a['source_id'],sidB=b['source_id'],visits_A=len(A),visits_B=len(B),same_id=len(co),
           close_time=sum(x<35. for x in closest),common_image=len(overlap),
           identical=sum(z['identical'] for z in rows),used_identical=sum(z['inA']*z['inB']*z['identical'] for z in rows),
           used_B_in_A=sum(z['inB']*z['identical'] for z in rows))
    return g0,rows,ccd
def run():
    m={(x['key'],x['body']):x for x in read(F/'sources.csv')}
    out=[];visits=[]
    for key,b in sorted(m,key=lambda v:(v[0]!='scr83',v)):
        if b!='A':continue
        root=D.parent/m[key,b]['collection']/'data'
        s,v,w=pair(root,key,m[key,b],m[key,'B'])
        out.append(s);visits+=v
        print(key,s['common_image'],s['identical'],s['same_id'],s['used_identical'],len(w),flush=True)
        if w:put(F/(key+'_duplicates.csv'),w)
    put(D.parent/'results/window_pairs.csv',out)
    put(D.parent/'results/window_repeated.csv',visits)
if __name__=='__main__':run()
