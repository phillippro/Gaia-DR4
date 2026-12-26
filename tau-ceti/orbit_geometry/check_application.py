"""End-to-end tests of apply_offset.py on the actual Tau Ceti folds."""
from offset_training import *
from apply_offset import apply,records,MODES
import subprocess,csv,io

def main():
    d,_=eg.get()
    s=st.tau_star()
    q=st.table('tau_input')
    assert list(q.transit_id)==list(d.transit_id)
    for k in eg.PAR+['group']:q[k]=d[k]
    q.to_csv(eg.R/'tau_visits.tsv',sep='\t',index=False,float_format='%.17g')
    rows=records(eg.R/'tau_visits.tsv')
    r=eg.read('offset_target')
    z=eg.read('preserve_scores')
    A=eg.wave(d,eg.DAYS)[0]
    v=590.*A@eg.projected(48,60,311)
    out=[]
    for m,key in enumerate(st.METHODS):
        for mode in MODES:
            full=apply(rows,key,mode)
            eg.check(np.array([float(x['corrected_uas']) for x in full]),d[key+'_visits_y'])
            test=[dict(t,**{key:str(float(t[key])+w)}) for t,w in zip(rows,v)]
            orbit=apply(test,key,mode)
            change=orbit[0]['target_offset_uas']-full[0]['target_offset_uas']
            if mode in ('external','preserve'):eg.check(change,0.,1.e-7)
            e=np.zeros(len(rows));f=np.zeros(len(rows))
            for j,g in enumerate(np.unique(s.g)):
                fold=[dict(row,**{key:str(x)}) for row,x in zip(rows,s.fold[j,:,m])]
                sub=apply(fold,key,mode,int(g))
                add=apply([dict(t,**{key:str(float(t[key])+w)}) for t,w in zip(fold,-v)],key,mode,int(g))
                ix=np.flatnonzero(s.g==g)
                assert sum(y['fit_subset']=='omitted' for y in sub)==len(ix)
                for i in ix:e[i]=sub[i]['residual5_uas'];f[i]=add[i]['residual5_uas']
                if mode=='preserve':
                    eg.check(sub[0]['target_offset_uas'],add[0]['target_offset_uas'],1.e-7)
            if mode=='preserve':
                rec=z[z.method==key].iloc[0]
            else:
                rule='fixed' if mode=='external' else mode
                rec=r[(r.method==key)&(r.rule==rule)].iloc[0]
            eg.check([eg.rms(e),eg.rms(f)],[rec.no_orbit,rec.reported],1.e-6)
            val=subprocess.run([sys.executable,str(eg.R/'apply_offset.py'),str(eg.R/'tau_visits.tsv'),
                         '--method',key,'--mode',mode],capture_output=True,text=True,check=True)
            cli=list(csv.DictReader(io.StringIO(val.stdout),delimiter='\t'))
            assert len(cli)==len(rows)
            eg.check([float(x['residual5_uas']) for x in cli],[x['residual5_uas'] for x in full])
            out.append(dict(method=key,mode=mode,target_ua=full[0]['target_offset_uas'],fraction=full[0]['fraction'],
                  injection_effect=change,held=eg.rms(e),reported=eg.rms(f),full_rms=eg.rms([x['residual5_uas'] for x in full])))
    for bad,omit in [(rows[:3],None),(rows+[rows[0]],None),(full,None),(rows,998877),
                 ([dict(t,source_id='0') for t in rows],None),([dict(rows[0],source_id='123')]+rows[1:],None)]:
        try:apply(bad,'median','preserve',omit)
        except ValueError:pass
        else:raise AssertionError('unexpected acceptance')
    eg.save('application_checks',out)
    print('Verified 240 held groups twice, eight full CLI runs and six input rejection tests.')
    print(pd.DataFrame(out).round(5).to_string(index=False))
if __name__=='__main__':main()
