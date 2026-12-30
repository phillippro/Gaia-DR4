"""Matched-seed sensitivity to the Hipparcos record alignment."""
from robust_summary import *
from wide_profile_view import unique
def run():
    u=stack('young/tables/hip?_Hipupdate*.csv')
    assert len(u)==120
    for k,t in group(u,'case j rep').items():
        assert len(t)==4 and len(set(q['seed'] for q in t))==1
        assert len(set(q['N'] for q in t))==1
    pairs=[(0,2,'B0'),(1,3,'ABA'),(0,1,'A0'),(0,3,'AB0'),(0,4,'AA0'),(1,2,'BA')]
    output=[];detail=[]
    for (target,case),t in sorted(group(u,'target case').items()):
        label=target[8:] or 'U';assert label in ('J','K','N','U')
        lookup=unique(t,'rep j');assert len(lookup)==15
        joint=group(t,'j')
        ev=[lse(floats(joint[str(j),],'lnZ'))-log(3.) for j in range(5)]
        null=joint['0',]
        q=dict(target=target,variant=label,test=case,n=3,N=sum(floats(t,'N')),nhip={'J':78,'K':78,'U':80,'N':0}[label])
        join(q,t,'ess noise_eff',[min],['min']);join(q,t,'maxweight peak_noise',[max],['max'])
        join(q,null,'MB50 axis50 parallax50',[median],[''])
        for j,k,edge in pairs:
            a=[float(lookup[str(i),str(k)]['lnZ'])-float(lookup[str(i),str(j)]['lnZ']) for i in range(3)]
            d=ev[k]-ev[j]
            q[edge]=d;q['BF_'+edge]=exp(d)
            detail.append(dict(variant=label,test=case,edge=edge,ln=d,BF=exp(d),minimum=min(a),maximum=max(a),spread=max(a)-min(a)))
        q['mix']=(exp(q['B0'])+exp(q['AB0']))/(1.+exp(q['A0']))
        output.append(q)
    src=unique(detail,'test variant edge')
    for t in detail:
        t['diff_old']=t['ln']-src[t['test'],'U',t['edge']]['ln']
        t['diff_J']=t['ln']-src[t['test'],'J',t['edge']]['ln']
    summary('hip64892_update',output);summary('hip64892_edges',detail)
    for t in output:print(t['variant'],t['test'],*(round(t[k],6) for k in ['BF_B0','BF_ABA','BF_A0','mix','MB50']))
if __name__=='__main__':run()
