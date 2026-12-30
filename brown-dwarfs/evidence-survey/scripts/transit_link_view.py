"""Compare two placements of the photometric clock using matched priors."""
from bright_view import *
def main():
    d=stack(prefix+'parallel/*.csv')
    allterms=[];out=[]
    assert len(d)==148*6
    for lab,g in labels(d,'rv frame band'):
        a={}
        for (name,),v in group(g,'term').items():
            q=dict(**lab,term=name,**zrow(v));q['split']=max(floats(v,'split'))
            quant(q,v,'K mA_E same_B_E mB_J angle_B ang_uas')
            a[name]=q;allterms.append(q)
        assert len(a)==6
        x=a['T']
        r=dict(**lab,reps=x['reps'],n=x['N'],ess_min=min(s['least_ess']for s in a.values()),ess_base=x['ess_base'],peak=max(t['peak']for t in a.values()),
              velocity=x['velocity'],qr=x['qr'],parity=x['parity'],warning=max(t['warning']for t in a.values()))
        for name,t in a.items():r['log'+name]=t['logz'];r['sd_'+name]=t['sd']
        for p,q in [('T','mirror'),('T_sky','mirror'),('TB','T')]:
            h=p+'_'+q
            s,L,lo,hi=paired(g,p,q)
            r.update({h:s,h+'_sd':L,h+'_low':lo,h+'_high':hi,'ratio_'+h:exp(s)})
        for k in ['K','mA_E','same_B_E','ang_uas']:
            for j in ('16','50','84','95'):r[k+j]=x[k+j]
        for j in ('16','50','84','95'):r['mB_J'+j]=a['TB']['mB_J'+j]
        out.append(r)
    summary('hip54597_matched_clock',out);summary('hip54597_matched_terms',allterms)
if __name__=='__main__':main()
