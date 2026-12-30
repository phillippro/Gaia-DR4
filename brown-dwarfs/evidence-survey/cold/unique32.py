"""Sensitivity to repeated allocations on the primary W32 scan."""
from singles import *
def run(variant,band,power,rep):
    item,=vf.rd(HERE/'near/repeats_survey.csv')
    assert item['field']=='w32'
    omit={'one':[item['omit']],'other':[item['keep']],'neither':[item['omit'],item['keep']],'both':[]}[variant]
    initial=ll.scans
    def filtered(k,tags):
        rows,metadata,cm=initial(k,tags)
        keep=[i for i,v in enumerate(metadata)if v['transit_id']not in omit]
        assert len(keep)==len(metadata)-len(omit)
        sample=[]
        for i in keep:
            x=list(rows[i])
            if i-1 not in keep:x[9]=0.
            sample.append(x)
        return sample,[metadata[i]for i in keep],cm
    ll.scans=filtered
    try:calc('w32','narrow','nohip_wideacc',band,'fixed',power,rep,'alloc_'+variant)
    finally:ll.scans=initial
if __name__=='__main__':
    i=int(os.environ.get('SLURM_ARRAY_TASK_ID','0'))
    rep,sub=divmod(i,8);v,b=divmod(sub,2)
    run(('one','other','neither','both')[v],('short','wide')[b],int(sys.argv[1]),rep)
