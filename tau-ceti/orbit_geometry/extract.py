"""Reconstruct target-only inputs from the companion study in the next directory."""
from pathlib import Path
import sys,os,json,hashlib
HERE=Path(__file__).resolve().parent
UP=Path(os.environ.get("TAU_STUDY",HERE.parent/'independent_validation')).resolve()
sys.path.insert(0,str(UP))
from study import *
from positive import held
from target_checks import shape,DAYS,harmonics
from host_groups import TRIALS
from rv_limits import AU

def write_table(k,a):
    pd.DataFrame(a).to_csv(HERE/(k+'.tsv'),sep='\t',float_format='%.17g',index=False)
def main():
    assert ROOT==UP
    assert digest(HERE/'Plan.md')==(HERE/'Plan.sha256').read_text().split()[0]
    lock()
    s=tau_star()
    t=table('tau_ceti_corrections')
    assert len(s.g)==59 and s.st.groups==30 and list(t.transit_id)==list(s.a.transit_id)
    p=original()
    R=s.a[BASIS+['source_id','transit_id','year_offset','group','fov','row']].copy()
    v=wave(s.a,DAYS)[0]@shape()
    H=table('host_tau')
    catalog=table('tau_checks')
    log=[]
    for m,key in enumerate(METHODS):
        for name in ['raw']+TRIALS:
            b=fit(p,m,name,p.train)
            if name in NAMES:close(b,coefs(m,name)[0])
            y=s.y[:,m]-s.corr(b)
            for variant,X in [('base',s.X),('K35',np.c_[s.X,harmonics(s)]),('freeAL',np.c_[s.X,np.ones(len(s.g))])]:
                if variant!='base' and name!='visits':continue
                tag=key+'_'+name+('_'+variant if variant!='base' else '')
                e=held(s,m,y,X)
                R[tag+'_y']=y
                R[tag+'_held']=e
                e2=held(s,m,y-590*v,X)
                if variant=='base' and name in TRIALS:
                    q=H[(H.method==key)&(H.model==name)].iloc[0]
                    close(rms(e),q.cv5)
                    close(rms(held(s,m,y,np.c_[X,wave(s.a,DAYS)[0]])),q.cv9)
                if variant=='base' and name=='visits':
                    close(e,t[key+'_held_5'])
                    close(residual(X,590*v),t[key+'_predicted_590'])
                    close(residual(X,y),t[key+'_residual_5'])
                if name in ('raw','old','visits'):
                    ref=catalog[(catalog.method==key)&(catalog.model==name)&(catalog.fit==('AL_constant' if variant=='freeAL' else variant))].iloc[0]
                    close([rms(e),rms(e2)],[ref.cv5,ref.cv_590])
                log.append(dict(tag=tag,method=key,model=name,nuisance=variant,no_orbit=rms(e),
                             reported=rms(e2),fit_rms=rms(residual(X,y))))
    for k,x in enumerate(harmonics(s).T):R['harmonic'+str(k)]=x
    write_table('scans',R)
    write_table('calibrations',log)
    a=table('tau_lick',I)
    write_table('velocities',a)
    print(len(R),'visits with',len(log),'alternatives,',len(a),'Lick bins')
    rec={'reference':'2026-12-25','reference_epoch_jd':float(EPOCH),'parallax_mas':float(s.st.parallax),
        'source_id':TAU,'au_m':float(AU),'reference_geometry':table('reported',I).iloc[0].to_dict(),
        'parent':{str(x.relative_to(UP)):digest(x) for x in [I/'reported.tsv',I/'calibration.json',I/'tau_lick.tsv',
           ROOT/'mirror/esa_tau.csv',O/'face_geometry.tsv',O/'host_tau.tsv',O/'tau_ceti_corrections.tsv',O/'tau_checks.tsv']},
        'inputs':{k:digest(HERE/k) for k in ['scans.tsv','calibrations.tsv','velocities.tsv']}}
    (HERE/'provenance.json').write_text(json.dumps(rec,indent=2,allow_nan=False,default=lambda x:x.item())+'\n')
if __name__=='__main__':main()
