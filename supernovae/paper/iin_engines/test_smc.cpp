// Regression test of the *same* SMC transition and evidence estimator as smc.cpp.
// Integrate eight independent Gaussian kernels on a unit cube. Thirteen other
// coordinates are uninformative. The reference integral is an erf product.
#include "model.hpp"
double center(int j){return .21+j*.07;}
double scale0(int j){return .022+.006*j;}
struct TestLikelihood:public Likelihood{
    using Likelihood::Likelihood;
    Result operator()(const Vec& u,vector<double>* =nullptr) {
        Result r;for(int j=0;j<8;j++)r.ll-=.5*sq((u[j]-center(j))/scale0(j));
        return r;
    }
};
#define main production_main
#define Likelihood TestLikelihood
#include "smc.cpp"
#undef main
#undef Likelihood
int main(){
    Data d;Model m(1,0);
    double truth=0.;
    for(int j=0;j<8;j++){
        double a=center(j),s=scale0(j);
        truth+=log(s*SQRT2PI*.5*(erf((1-a)/sqrt(2)/s)+erf(a/sqrt(2)/s)));
    }
    double acc=0;
    cout<<setprecision(12)<<"rep,seed,stages,truth,estimate,error,posterior_mean0,prior_mean10\n";
    for(int rep=0;rep<6;rep++){
        Run r(d,m,1536,16,79191+rep,"unused");
        int stage=0;
        while(r.beta<1.){
            require(++stage<300,"schedule did not terminate");
            r.reweight();r.mutate();
        }
        double x=0.,y=0.;for(const auto& a:r.pop){auto u=a.unpack(r.D);x+=u[0]/r.n;y+=u[10]/r.n;}
        cout<<rep<<","<<79191+rep<<","<<stage<<","<<truth<<","<<r.logZ<<","<<r.logZ-truth<<","<<x<<","<<y<<endl;
        require(abs(x-.21)<.01&&abs(y-.5)<.11&&abs(r.logZ-truth)<1.4,"toy discrepancy");
        acc+=r.logZ-truth;
    }
    require(abs(acc/6)<.5,"mean toy error");
    return 0;
}
