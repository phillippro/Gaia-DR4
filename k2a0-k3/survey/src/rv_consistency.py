"""Can the AL photocentre orbit describe a dark companion about the measured RV primary?"""
from follow import *
from driver import stringify
import json,os
sid=2907602738096182784
r=next(x for x in pd.read_csv('input/sample.csv').itertuples() if x.source_id==sid)
v=pd.read_pickle('work/pilot.pkl')
rv=readrv()[sid]
rv=rv[rv.good].sort_values('t')
a=json.loads(Path('work/al/'+str(sid)+'.json').read_text())
assert len(rv)==66
out={}
for mode in ['control','free']:
 m=Model(r,v[v.source_id==sid],mode=mode)
 d=m.fit(np.array(a['k3_z']),maxeval=450)
 j=Model(r,v[v.source_id==sid],rv,mode=mode)
 P,e,ph=d.els[-1]
 B,A,G,F=d.beta[-4:]
 w=(np.arctan2(B-F,A+G)-np.arctan2(B+F,A-G))/2
 i=np.arccos(np.clip((A*G-B*F)/amp(d)**2,-1,1))
 K=TAU*149597870.7/(86400*P)*amp(d)/d.beta[2]*np.sin(i)/np.sqrt(1-e*e)
 D=j.rvdesign(d.z)
 S=D[:,-2:]@np.array([np.cos(w),-np.sin(w)])
 y=j.ry
 def ms(s):
    R=solve(D[:,:-2],y-s*S)[0]
    return dict(rms_kms=np.sqrt(np.mean((R/j.rw)**2)),weighted_ss=R@R)
 R0=solve(D[:,:-2],y)[0];R1=solve(D[:,:-2],S)[0]
 kfit=(R0@R1)/(R1@R1)
 rms=np.sqrt(np.mean((solve(D,y)[0]/j.rw)**2))
 out[mode]=dict(P=P,e=e,plx=d.beta[2],amp=amp(d),inc_deg=np.rad2deg(i),K_dark=K,K_signed_fit=kfit,
     fixed_phase_free_K=ms(kfit),no_third=ms(0),positive_node=ms(K),negative_node=ms(-K),free_quadratures_rms=rms)
print(out)
Path('output/rv_consistency.json').write_text(json.dumps(out,default=stringify,indent=2))
