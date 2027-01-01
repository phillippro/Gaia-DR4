"""Create a separate five-body library, retaining the verified four-body observation code."""
from pathlib import Path
from freeze import ROOT

def patch(x,a,b):
    assert x.count(a)==1,a
    return x.replace(a,b)

def main():
    out=ROOT/"tmp"
    out.mkdir(exist_ok=True)
    src=ROOT/"src"
    shim=(src/"rebound_c.c").read_text()
    shim=patch(shim,"int march(", '#include "monitor.h"\nint march_extra(')
    shim=patch(shim,"double *err){","double *err,int host,double *diag){")
    shim=patch(shim,"const struct reb_particle a=sim->particles",'''if(observe_orbit(sim,host,diag)){
            reb_simulation_free(sim);return 3;
        }
        const struct reb_particle a=sim->particles''')
    (out/"five.c").write_text(shim)
    cpp=(src/"newton.cpp").read_text().split('extern "C" void trajectory_test')[0]
    cpp=patch(cpp,'extern "C" int march(', '#include "split.hpp"\nextern "C" int march_extra(')
    cpp=patch(cpp,'const int*,double*,double*);','const int*,double*,double*,int,double*);')
    cpp=patch(cpp,"double*out,double*err)const{","double*out,double*err,const double*extra,double*diag)const{")
    cpp=patch(cpp,'initial[4*7]','initial[5*7]')
    cpp=patch(cpp,'std::vector<Event> req;', '''int h=split_subsystem(initial,nb,extra,diag);
        if(h<2){err[0]=-3.;return;}
        std::vector<Event> req;''')
    cpp=patch(cpp,"int rc=march(","int rc=march_extra(")
    cpp=patch(cpp,"state.data()+start*6,err);","state.data()+start*6,err,h,diag);")
    cpp+='''extern "C" void trajectory_five(int nrow,int threads,int n,int nr,double eps,const double*rot,
    const double*obs,const double*rv,const double*p,const double*b,const double*extra,double*pred,
    double*err,double*diag){
    Direct model;model.n=n;model.nr=nr;model.a=obs;model.r=rv;model.cd=false;model.tol=eps;model.rb.load(rot);
    std::atomic<int> next(0);
    auto work=[&](){
        for(;;){int i=next++;if(i>=nrow)return;
            model.run(p+30*i,b+11*i,pred+(n+nr)*i,err+4*i,extra+9*i,diag+12*i);
        }
    };
    std::vector<std::thread> pool;
    for(int i=1;i<threads;i++)pool.emplace_back(work);
    work();for(auto&worker:pool)worker.join();
}
'''
    (out/"five.cpp").write_text(cpp)
    build=(src/"build_newton.sh").read_text()
    build=build.replace("src/rebound_c.c","tmp/five.c").replace("src/newton.cpp","tmp/five.cpp")
    build=build.replace(" -fPIC"," -Isrc -Istudy -fPIC").replace("tmp/cshim.","tmp/five_shim.").replace("tmp/newton.","tmp/five.")
    assert "tmp/five.so" in build and "tmp/five_shim" in build and "-Istudy" in build
    (out/"build_five.sh").write_text(build)

if __name__=="__main__":main()

