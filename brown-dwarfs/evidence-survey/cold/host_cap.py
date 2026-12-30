"""Full frequency trials with the original physical amplitude constraint."""
from host_search import *
def run(tag,code,model,setup,k,group,step,rep,limit):
    r=template(code,model,setup)
    y=Subset(r,'joint')
    n=int(np.ptp(y.t)*(2.-1./300.)*step)+1
    grid=np.linspace(1./300.,2.,n)
    m=([620.,155.,780.]if code.startswith('h23')else [56.,125.,178.])[k-1]
    seed=zlib.crc32(f'phys_{code}_{k}_{group}'.encode())
    # Use identical null sign sets for different calibration choices.
    p=constrained(y,k-1,grid,m,limit,5.,group,rep,seed)
    info=dict(tag=tag,code=code,model=model,setup=setup,side=k,rank=y.rank,dim=y.m,
              n=y.n,nblocks=len(np.unique(np.floor(y.t/group))),**p)
    print(code,model,setup,k,group,*[round(info[z],6)for z in ('P','mass','power','null50','null95','null99','tail')],flush=True)
    d=WIN/tag;d.mkdir(exist_ok=True)
    save(d/f'cap_{code}_{model}_{setup}_{k}_{group}_{limit}.csv',[info])
if __name__=='__main__':
    tag,codes,models,setups,sides,groups,step,rep,limit=sys.argv[1:10]
    jobs=list(product(codes.split(','),models.split(','),setups.split(','),map(int,sides.split(',')),map(float,groups.split(','))))
    run(tag,*jobs[int(os.getenv('SLURM_ARRAY_TASK_ID',0))],int(step),int(rep),float(limit))
