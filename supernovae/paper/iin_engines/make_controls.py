"""Generate the extra scenarios from the exact frozen production runner.

Run in the directory containing runner.sha. Only controls/ is generated.
No numerical changes to modes 0–4 are intended. controls.slurm checks the
original pilot byte for byte. control_checks.cpp verifies physical limits.
"""
from pathlib import Path
from hashlib import sha256

def design():
    # (scenario, model) pairs in Slurm array order. Three independent seeds
    # per cell. The high-resolution subset is kept separate in every table.
    normal = [(5,4), (6,3), (7,1), (7,2), (7,5)]
    normal += [(8,m) for m in range(1,6)]
    normal += [(9,4), (10,3), (11,4), (12,3)]
    deep = [(0,m) for m in range(1,6)] + [(5,4),(6,3)]
    for task,(mode,m) in enumerate(normal):
        for r in range(3):
            yield task,mode,m,r,3000000000+7919*(mode*100+m*10+r),4096,24
    for i,(mode,m) in enumerate(deep):
        for r in range(3,6):
            yield len(normal)+3*i+r-3,mode,m,r,3100000000+7919*(mode*100+m*10+r),8192,48

def generate():
    for line in Path("runner.sha").read_text().splitlines():
        h,f = line.split()
        if sha256(Path(f).read_bytes()).hexdigest()!=h:
            raise ValueError("Unexpected original file: "+f)
    directory=Path("controls")
    directory.mkdir(exist_ok=True)
    s=Path("model.hpp").read_text()
    def edit(before,after):
        nonlocal s
        if s.count(before)!=1:
            raise ValueError("Expected exactly one match for "+before)
        s=s.replace(before,after)

    edit("mode<=4","mode<=12")
    edit("errscale(trial==3?", "errscale((trial==3||trial==9||trial==10)?")
    edit("(M.mode==3?2:0)", "(M.errscale>1.?2:0)")
    edit("dim=names.size();",'''if(mode==5||mode==9||mode==11)require(id==4,"contiguous shells only");
        if(mode==6||mode==10||mode==12){
            require(id==3,"evolving efficiency requires a wind");
            names.insert(names.end(),{"transitionDay","lateEff","steepness"});
        }
        if(mode==7)require(id==1||id==2||id==5,"trapping requires central power");
        dim=names.size();''')
    edit("double lT[4],lH[3];",'''double lT[4],lH[3];
    double transition=0.,ratio=1.,steep=1.;
    bool trapped=false;''')
    edit("for(double& x:lT)x=log(L(3800.,24000.));",'''for(int i=0;i<4;++i){
            bool capped=i>=2&&(M.mode==8||M.mode==11||M.mode==12);
            lT[i]=log(L(3800.,capped?12000.:24000.));
        }''')
    edit("gap=U(0.,400.)","gap=U(0.,(M.mode==5||M.mode==9||M.mode==11)?0.:400.)")
    edit("double dur=M.id==4?",'''if(M.mode==6||M.mode==10||M.mode==12)ratio=1./eff;
            double dur=M.id==4?''')
    edit("if(j!=M.dim)",'''if(M.mode==6||M.mode==10||M.mode==12){
            transition=L(100.,1200.);
            ratio*=U(.05,1.);
            steep=L(1.,30.);
        }
        trapped=M.mode==7;
        if(j!=M.dim)''')
    edit("double f=t<=0?","double f=(trapped||t<=0)?")
    edit("if(w>=0)a+=winds[w].power(t);",'''if(w>=0){
            double e=1.;
            if(transition>0.)e=ratio+(1.-ratio)/(1.+pow(t/transition,steep));
            a+=e*winds[w].power(t);
        }''')
    edit("erot+winds[0].energy()", "erot+max(1.,ratio)*winds[0].energy()")
    (directory/"model.hpp").write_text(s)
    (directory/"smc.cpp").write_bytes(Path("smc.cpp").read_bytes())
    (directory/"plan.tsv").write_text("".join("\t".join(map(str,row))+"\n" for row in design()))
    files=["controls/model.hpp","controls/smc.cpp","controls/plan.tsv","controls.slurm","control_checks.cpp"]
    (directory/"checks.sha").write_text("".join(sha256(Path(f).read_bytes()).hexdigest()+"  "+f+"\n" for f in files))
if __name__=="__main__":
    generate()
