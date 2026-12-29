#include "model.hpp"
#include <chrono>
int main(){
    Data d;
    double total=0.;
    for(int i=0;i<=100;i++){
        double t=i*.1, x=Curve::step(0.,2.,2.,t*t);
        require(abs(x-2*(1-exp(-t*t)))<1e-12,"constant heating");
    }
    for(int m=1;m<=5;m++){
        Model model(m,0);
        Vec u{};u.fill(.5);
        Physical p(model,u);
        double ek=p.ek*1.e-51;
        if(p.nw>0){
            double frac=1.;
            double E=0.;
            for(int j=0;j<p.nw;j++){frac*=1.+p.winds[j].mu;E+=p.winds[j].energy();}
            require(abs(E/p.ek-.525*(1.-1./frac))<1.e-9,"kinetic budget");
        }
        Likelihood fit(d,model),fine(d,model,.004);
        vector<double> a,b;
        auto r=fit(u,&a);auto rf=fine(u,&b);
        require(a.size()==230&&b.size()==230,"predictions");
        double worst=0.;
        for(size_t i=0;i<a.size();i++){
            require(a[i]>=-1.e-10&&isfinite(a[i]),"negative model");
            worst=max(worst,abs(a[i]-b[i])/(abs(b[i])+d.obs[i].e));
        }
        double radiated=fit.curve.integ.back()*UNIT;
        require(radiated>0&&radiated<p.injected()*1.01,"diffusion energy budget");
        cout<<"model "<<m<<" dimensions "<<model.dim<<" td "<<p.td<<" Ek51 "<<ek
            <<" Erad51 "<<radiated/1.e51<<" logL "<<r.ll<<" refined "<<rf.ll<<" rel.diff "<<worst<<endl;
        require(worst<.06,"grid convergence");
        mt19937_64 gen(20261229);uniform_real_distribution<double> dist;
        auto start=chrono::steady_clock::now();
        for(int i=0;i<500;i++){for(auto&v:u)v=dist(gen);total+=fit(u).ll;}
        cout<<"us/eval "<<chrono::duration<double>(chrono::steady_clock::now()-start).count()*2000<<endl;
    }
    require(isfinite(total),"random trials");
    cout<<"PASS constant heating, energetics, resolution, 2500 random likelihoods "<<total<<endl;
}
