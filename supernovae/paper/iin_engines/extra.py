"""Complete the two interaction controls in the optical and distance tests."""
from pathlib import Path
from hashlib import sha256

def extra_design():
    for task in range(6):
        mode,m=13+task,4-task%2
        for rep in range(3):
            yield task,mode,m,rep,3300000000+7919*(task*10+rep),4096,24

def generate():
    for line in Path('controls/checks.sha').read_text().splitlines():
        h,f=line.split()
        if sha256(Path(f).read_bytes()).hexdigest()!=h:raise ValueError(f)
    root=Path('extra')
    root.mkdir(exist_ok=True)
    s=Path('controls/model.hpp').read_text()
    def replace(a,b,n=1):
        nonlocal s
        if s.count(a)!=n:raise ValueError(a)
        s=s.replace(a,b)
    replace('ir(trial!=1)','ir(trial!=1&&trial!=13&&trial!=14)')
    replace('mode<=12','mode<=18')
    for prefix,n in [('',1),('M.',2)]:
        for modes in [(5,9,11,13,15,17),(6,10,12,14,16,18)]:
            def test(seq):
                return '||'.join(prefix+'mode=='+str(i) for i in seq)
            replace(test(modes[:3]),test(modes),n if modes[0]==6 else 1)
    replace('if(M.mode==2||M.mode==4){D=val[4]=M.mode==2?34.8:53.2;}', '''if(M.mode==2||M.mode==15||M.mode==16)D=val[4]=34.8;
        if(M.mode==4||M.mode==17||M.mode==18)D=val[4]=53.2;''')
    (root/'model.hpp').write_text(s)
    (root/'smc.cpp').write_bytes(Path('smc.cpp').read_bytes())
    (root/'plan.tsv').write_text(''.join('\t'.join(map(str,row))+'\n' for row in extra_design()))
    files=['extra/model.hpp','extra/smc.cpp','extra/plan.tsv','extra.slurm','extra_checks.cpp']
    (root/'checks.sha').write_text(''.join(sha256(Path(f).read_bytes()).hexdigest()+'  '+f+'\n' for f in files))
if __name__=='__main__':
    generate()
