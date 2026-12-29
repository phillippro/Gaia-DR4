// Sequential Monte Carlo for a sequence of power posteriors, with logit coordinates.
// C++17, no external packages. One model/selection/replicate per Slurm task.
#include "model.hpp"
#include <cstdio>
struct Particle{
    Vec z{};
    double lp=0,ll=0;
    Vec unpack(int D)const{
        Vec u{};for(int j=0;j<D;j++)u[j]=1./(1.+exp(-z[j]));return u;
    }
};
double jac(double x){return -abs(x)-2.*log1p(exp(-abs(x)));}
double quant(vector<double> v,double p){
    size_t k=size_t(p*(v.size()-1)+.5);
    nth_element(v.begin(),v.begin()+k,v.end());return v[k];
}
struct Run{
    mt19937_64 g;
    uniform_real_distribution<double> randu;
    normal_distribution<double> norm;
    Model model;int n,D,steps;
    string base;
    Likelihood fun;
    vector<Particle> pop;
    double beta=0.,logZ=0.;
    long long evals=0;
    double ur(){return max(1.e-14,min(1.-1.e-14,randu(g)));}
    int pick(int m){return int(ur()*m);}
    Run(const Data& d,Model m,int size,int sweeps,long long seed,string path):
        g(seed),model(m),n(size),D(m.dim),steps(sweeps),base(path),fun(d,m),pop(size){
        require(n%2==0&&n>=64&&steps>=1,"invalid SMC size");
        for(auto& a:pop){
            for(int i=0;i<D;i++){double u=ur();a.z[i]=log(u/(1.-u));a.lp+=jac(a.z[i]);}
            a.ll=fun(a.unpack(D)).ll;
        }evals=n;
    }
    double reweight(){
        double hi=-1.e300;for(auto& a:pop)hi=max(hi,a.ll);
        vector<double> w(n);
        auto ess=[&](double b){
            double s=0.,ss=0.;
            for(int i=0;i<n;i++){w[i]=exp((b-beta)*(pop[i].ll-hi));s+=w[i];ss+=sq(w[i]);}
            return s*s/ss;
        };
        double b=1.;
        if(ess(b)<.77*n){
            double l=beta,r=1.;
            for(int k=0;k<48;k++){double v=(l+r)*.5;if(ess(v)<.77*n)r=v;else l=v;}
            b=(l+r)*.5;
        }
        double e=ess(b);double sum=accumulate(w.begin(),w.end(),0.);
        logZ+=log(sum/n)+(b-beta)*hi;beta=b;
        vector<Particle> q(n);
        int j=0;double random=ur(),part=w[0];
        for(int i=0;i<n;i++){
            double mark=(i+random)*sum/n;
            while(j+1<n&&mark>part)part+=w[++j];
            q[i]=pop[j];
        }
        pop.swap(q);shuffle(pop.begin(),pop.end(),g);
        return e;
    }
    int mutate(){
        // Each half is updated conditionally on the other, frozen half.
        // Random differences from ordered pairs are symmetric. A mixture of
        // single-variable and larger moves retains mobility near prior bounds.
        int acc=0,half=n/2;
        for(int k=0;k<steps;k++){
            for(int group=0;group<2;group++){
                int start=group*half,other=half-start;
                for(int i=start;i<start+half;i++){
                    Particle& a=pop[i];Particle b=a;
                    int r=pick(half),s=pick(half-1);if(s>=r)++s;
                    const auto& p=pop[other+r];const auto& q=pop[other+s];
                    double choice=ur();
                    bool single=choice<.20,whole=choice>.57;
                    int dim=pick(D);
                    double prob=choice<.39?.15:.4;
                    array<int,K> active{};int count=0;
                    for(int h=0;h<D;h++)if(whole||h==dim||(!single&&ur()<prob))active[count++]=h;
                    double scale=(ur()<.10?1.:2.38/sqrt(2.*count))*(.75+.5*ur());
                    for(int j=0;j<count;j++){
                        int h=active[j];double diff=p.z[h]-q.z[h];
                        if(single&&ur()<.5)b.z[h]+=norm(g)*(.03+ur()*1.45);
                        else b.z[h]+=scale*diff+.002*norm(g);
                        b.lp+=jac(b.z[h])-jac(a.z[h]);
                    }
                    b.ll=fun(b.unpack(D)).ll;evals++;
                    if(log(ur())<(b.lp-a.lp)+beta*(b.ll-a.ll)){a=b;acc++;}
                }
            }
        }
        return acc;
    }
    void output(int stage){
        ofstream draws(base+".draws"),pr(base+".pred"),sum(base+".pars"),out(base+".summary");
        require(pr&&draws&&sum&&out,"cannot open output");
        draws<<setprecision(11);pr<<setprecision(10);sum<<setprecision(10);out<<setprecision(13);
        auto names=model.names;
        for(auto s:{"NiMsun","tdDays","Ek51","Emax51","Erad3600_51","peakDay","peak43","L245","L610","Tgamma","E_rot51","tspin","R1_16","R2_16"})names.push_back(s);
        draws<<"logL";for(auto& s:names)draws<<","<<s;draws<<"\n";
        vector<vector<double>> vals(names.size()),pred(fun.d.obs.size());
        vector<double> all_ll,changes;
        int imax=max_element(pop.begin(),pop.end(),[](auto& a,auto& b){return a.ll<b.ll;})-pop.begin();
        vector<double> best;Result opt;
        Likelihood precise(fun.d,model,.008);
        for(int i=0;i<n;i++){
            auto u=pop[i].unpack(D); Physical p(model,u);vector<double> y;
            auto r=fun(u,&y);
            if(i==imax){opt=r;best=y;}
            if(i<128||i==imax)changes.push_back(precise(u).ll-r.ll);
            for(size_t j=0;j<y.size();j++)pred[j].push_back(y[j]);
            auto& curve=fun.curve;
            auto power=[&](double x){
                int j=lower_bound(curve.t.begin(),curve.t.end(),x)-curve.t.begin();
                return lin(curve.lum[j-1],curve.lum[j],(x-curve.t[j-1])/(curve.t[j]-curve.t[j-1]));
            };
            double rad1=0,rad2=0;
            if(p.nw){
                rad1=p.v*1.e5*DAY*(p.winds[0].end/(1.+.5*p.winds[0].mu))/1.e16;
                if(p.nw==2)rad2=rad1+p.v*1.e5/(1.+p.winds[0].mu)*DAY*(p.winds[1].start-p.winds[0].end)/1.e16;
            }
            int ipeak=max_element(curve.lum.begin(),curve.lum.end())-curve.lum.begin();
            vector<double> captures(p.val.begin(),p.val.begin()+D);
            for(double v:{p.ni,p.td,p.ek/1.e51,p.injected()/1.e51,curve.integ.back()*UNIT/1.e51,curve.t[ipeak],
                         curve.lum[ipeak],power(245.),power(610.),p.tg,p.erot/1.e51,p.tp,rad1,rad2})captures.push_back(v);
            require(captures.size()==names.size(),"derived quantities");
            draws<<r.ll;
            for(size_t j=0;j<captures.size();j++){vals[j].push_back(captures[j]);draws<<","<<captures[j];}
            draws<<"\n";all_ll.push_back(r.ll);
        }
        sum<<"name,q05,q16,q50,q84,q95,best\n";pr<<"i,q16,q50,q84,best\n";
        for(size_t j=0;j<vals.size();j++){
            sum<<names[j];for(double q:{.05,.16,.5,.84,.95})sum<<","<<quant(vals[j],q);
            sum<<","<<vals[j][imax]<<"\n";
        }
        // Optical-only fits skip IR observations in the original ordering.
        int ix=0;
        for(size_t j=0;j<pred.size();j++){
            if(!model.ir&&fun.d.obs[j].band>=5)continue;
            pr<<j;for(double q:{.16,.5,.84})pr<<","<<quant(pred[ix],q);
            pr<<","<<best[ix]<<"\n";ix++;
        }
        out<<"model,mode,n,steps,stages,evals,logZ,maxLogL,medianLogL,grid16,grid50,grid84";
        for(auto s:{"G","g","r","i","Ha","W1","W2"})out<<","<<s;
        out<<"\n"<<model.id<<","<<model.mode<<","<<n<<","<<steps<<","<<stage<<","<<evals<<","<<logZ<<","<<opt.ll<<","<<quant(all_ll,.5);
        for(double q:{.16,.5,.84})out<<","<<quant(changes,q);
        for(auto s:opt.by)out<<","<<s;
        out<<"\n";
        draws.close();sum.close();pr.close();out.close();
        require(draws.good()&&sum.good()&&pr.good()&&out.good(),"write failed");
        cout<<"DONE "<<base<<" logZ="<<logZ<<" best="<<opt.ll<<" median refined delta logL="<<quant(changes,.5)<<endl;
    }
    void run(){
        ofstream logf(base+".trace");require(bool(logf),"no output path");
        logf<<"step,beta,ESS,logZ,acceptance,maxLL"<<endl;int stage=0;
        while(beta<1.){
            require(++stage<500,"temperature stalled");
            double ess=reweight();int a=mutate();
            double best=-1.e300;for(auto& v:pop)best=max(best,v.ll);
            logf<<setprecision(12)<<stage<<","<<beta<<","<<ess<<","<<logZ<<","<<double(a)/n/steps<<","<<best<<endl;
        }
        output(stage);
    }
};
int main(int argc,char** argv){
    if(argc!=7){cerr<<"usage: smc MODEL MODE N SWEEPS SEED OUTPUT_PREFIX\n";return 2;}
    Data d;Model m(atoi(argv[1]),atoi(argv[2]));
    Run run(d,m,atoi(argv[3]),atoi(argv[4]),atoll(argv[5]),argv[6]);
    run.run();
}
