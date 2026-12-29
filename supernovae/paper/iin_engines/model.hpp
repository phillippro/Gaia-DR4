// Conditional model comparison for SN 2015da. Times in rest days, power in 1e43 erg/s.
#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numeric>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
using namespace std;
constexpr double DAY=86400.,MS=1.98847e33,CL=2.99792458e10, PI=3.141592653589793;
constexpr double UNIT=1e43*DAY, SQRT2PI=2.5066282746310002;
constexpr int K=32, NF=121, NIR=19;
using Vec=array<double,K>;
using Row=array<double,NF>;
struct Datum{double t,y,e;int band,index;};
struct Result{ double ll=0;array<double,7> by{}; };
inline double sq(double x){return x*x;}
inline double lin(double a,double b,double x){return a+(b-a)*x;}
inline double logu(double a,double b,double x){return a*exp(x*log(b/a));}
inline void require(bool ok,const string& s){if(!ok)throw runtime_error(s);}
struct Data{
    vector<Datum> obs;
    Row table[14];
    double whit[4][19][19],f14,aha,line[4];
    Data(){
        ifstream f("inputs.dat");int n,nf;
        f>>n>>nf>>f14>>aha;
        require(f.good()&&n==230&&nf==NF,"incorrect data dimensions");
        for(double&x:line)f>>x;
        int count[7]={};
        for(int i=0;i<n;i++){
            Datum d; f>>d.t>>d.band>>d.y>>d.e;
            require(d.t>0&&d.e>0&&d.band>=0&&d.band<7,"bad measurement");
            d.index=count[d.band]++;obs.push_back(d);
        }
        require(count[5]==19&&count[6]==19,"IR shape");
        for(auto& r:table)for(double& x:r)f>>x;
        for(auto& m:whit)for(auto& r:m)for(double& x:r)f>>x;
        require(!f.fail(),"input truncated");
    }
    inline double response(int b,double logT,double ebv,bool dust=false) const{
        double j=dust?(logT-log(80.))*(NF-1)/log(25.):(logT-log(3000.))*(NF-1)/log(35000./3000.);
        j=clamp(j,0.,double(NF-1));int i=min(NF-2,int(j));double w=j-i;
        int k=dust?12+(b-5):2*(b<4?b:b-1);
        double a=lin(table[k][i],table[k][i+1],w);
        if(!dust&&b<4)a+=lin(table[k+1][i],table[k+1][i+1],w)*(ebv-.98);
        return exp(a);
    }
};
struct Wind{
    double start=0,end=0,w=1,amp=0,mu=0;
    void set(double t,double dur,double load,double ek,double eff){
        start=t;end=t+dur;mu=load;
        w=dur/(load+.5*load*load);amp=eff*ek/(w*UNIT);
    }
    double energy()const{return amp*w*UNIT*mu/(1.+mu);}
    double power(double t)const{
        double z=1.+2.*(t-start)/w;
        return amp/(z*sqrt(z));
    }
};
// Transform independent unit uniforms. The physical model and response are
// shared across data selections. Distance probes use the two indicated constants.
struct Model{
    int id,mode,dim;
    bool ir;
    double errscale;
    vector<string> names;
    Model(int type,int trial):id(type),mode(trial),ir(trial!=1),errscale(trial==3?1.7:1.){
        require(id>=1&&id<=5&&mode>=0&&mode<=4,"unknown model/trial");
        names={"Mej","v0","opacity","EBV","D","hostG","T35","T120","T430","T1200",
               "Ha60","Ha450","Ha1350","absorbed"};
        if(ir)names.insert(names.end(),{"nearFraction","nearWidth","farDelay","farWidth","Td518","q"});
        if(id==1||id==5)names.push_back("fNi");
        if(id==2)names.insert(names.end(),{"Pms","B14"});
        if(id>=3){
            names.insert(names.end(),{"Mcsm","eff","duration1"});
            if(id==4)names.insert(names.end(),{"massFrac1","gap","duration2"});
        }
        dim=names.size();require(dim<=K,"too many parameters");
    }
};
struct Physical{
    Vec val{};
    double m,v,op,ebv,D,host,frac,near=0,width=0,lag=0,wide=0,Td=0,q=0;
    double td,tg,ek,ni=0,erot=0,tp=1,mag=0,coeff=0;
    double lT[4],lH[3];
    Wind winds[2];int nw=0;
    Physical(const Model& M,const Vec& u){
        int j=0;
        auto U=[&](double a,double b){double x=lin(a,b,u[j]);val[j++]=x;return x;};
        auto L=[&](double a,double b){double x=logu(a,b,u[j]);val[j++]=x;return x;};
        m=L(3,40); v=L(1800,min(10000.,sqrt(1.e53/(MS*m))*1.e-5));op=L(.06,.34);
        ebv=U(.68,1.28);
        D=U(40.,66.4);
        if(M.mode==2||M.mode==4){D=val[4]=M.mode==2?34.8:53.2;}
        host=U(0,130);
        for(double& x:lT)x=log(L(3800.,24000.));
        for(double& x:lH)x=log(L(.0005,.25));
        frac=L(.005,.75);
        if(M.ir){near=U(.01,.99);width=L(10.,500.);lag=U(120.,760.);wide=L(150.,3800.);
                 Td=L(600.,1800.);q=U(0.,.95);}
        double vel=v*1.e5;
        ek=.5*m*MS*vel*vel;
        td=sqrt(2.*op*m*MS/(13.8*CL*vel))/DAY;
        tg=sqrt(3.*.03*m*MS/(4*PI*vel*vel))/DAY;
        if(M.id==1||M.id==5)ni=m*L(.001,.60);
        if(M.id==2){
            double P=L(.9,20.),B=L(.1,30.);
            double omega=2*PI/(P*.001),I=1.5e45,R=1.2e6;
            erot=.5*I*sq(omega);
            tp=3.*I*CL*CL*CL/(sq(B*1.e14)*sq(R*R*R)*sq(omega))/DAY;
            mag=erot/(tp*UNIT);
        }
        if(M.id>=3){
            double mc=L(.3,100.),eff=U(.05,1.);
            double dur=M.id==4?L(70.,1300.):L(300.,5000.);
            if(M.id==4){
                double a=U(.05,.95),gap=U(0.,400.),dur2=L(200.,5000.);
                winds[0].set(0.,dur,a*mc/m,ek,eff);
                winds[1].set(dur+gap,dur2,(1.-a)*mc/(m+a*mc),ek/(1.+a*mc/m),eff);
                nw=2;
            }else{winds[0].set(0.,dur,mc/m,ek,eff);nw=1;}
        }
        if(j!=M.dim)throw runtime_error("parameter order");
    }
    double heat(double t,int w)const{
        double a=0.;
        if(ni>0||mag>0){
            double f=t<=0?1.:-expm1(-sq(tg/t));
            if(ni>0)a=f*ni*(6.4078*exp(-t/8.8)+1.3522*exp(-t/111.3));
            else a=f*mag/sq(1.+t/tp);
        }
        if(w>=0)a+=winds[w].power(t);
        return a;
    }
    int zone(double t)const{
        if(nw&&t<winds[0].end)return 0;
        if(nw==2&&t>=winds[1].start&&t<winds[1].end)return 1;
        return -1;
    }
    double injected()const{
        return (6.4078*8.8+1.3522*111.3)*ni*UNIT+erot+winds[0].energy()+winds[1].energy();
    }
};
struct Curve{
    // Piecewise-linear heating in t^2, exact exponential update, split at shock edges.
    vector<double> t,lum,integ;
    vector<int> idx;
    explicit Curve(const Data& data,double dlog=.045){
        t={0.};
        for(double a=.0002;a<3600;a*=exp(dlog))t.push_back(a);
        for(const auto& o:data.obs)t.push_back(o.t);
        t.push_back(3600.);
        sort(t.begin(),t.end());t.erase(unique(t.begin(),t.end()),t.end());
        for(const auto& o:data.obs)idx.push_back(lower_bound(t.begin(),t.end(),o.t)-t.begin());
        lum.resize(t.size());integ.resize(t.size());
    }
    static double step(double last,double qa,double qb,double h){
        // h=(b^2-a^2)/td^2. Coefficients are positive and sum to one.
        double r=h>40.?1.:-expm1(-h);
        double z=h<1.e-4?h*(.5-h*(1./6-h/24.)):1.-r/h;
        return (1.-r)*last+(r-z)*qa+z*qb;
    }
    void solve(const Physical& p){
        double cut[3]={1.e9,1.e9,1.e9};
        if(p.nw)cut[0]=p.winds[0].end;
        if(p.nw==2){cut[1]=p.winds[1].start;cut[2]=p.winds[1].end;}
        int edge=0,zone=p.zone(0.);
        double td2=sq(p.td),qa=p.heat(0.,zone),a=0.,prev=0.,sum=0.;
        lum[0]=integ[0]=0.;
        for(size_t i=1;i<t.size();i++){
            while(edge<3&&cut[edge]<=t[i]){
                double b=cut[edge++];
                if(b>a){
                    double qb=p.heat(b,zone),next=step(prev,qa,qb,(b-a)*(b+a)/td2);
                    sum+=.5*(b-a)*(prev+next);prev=next;a=b;
                }
                zone=p.zone(a);qa=p.heat(a,zone);
            }
            if(t[i]>a){
                double b=t[i],qb=p.heat(b,zone),next=step(prev,qa,qb,(b-a)*(b+a)/td2);
                sum+=.5*(b-a)*(prev+next);prev=next;qa=qb;a=b;
            }
            lum[i]=prev;integ[i]=sum;
        }
    }
    double integral(double x)const{
        if(x<=0.)return 0.;
        if(x>=t.back())return integ.back();
        auto j=upper_bound(t.begin(),t.end(),x)-t.begin();
        // Piecewise-linear interpolation of the positive cumulative energy.
        return lin(integ[j-1],integ[j],(x-t[j-1])/(t[j]-t[j-1]));
    }
};
inline double anchor(double x,const double* v,const double* days,int n){
    if(x<=days[0])return v[0];
    for(int i=1;i<n;i++)if(x<days[i])return lin(v[i-1],v[i],(x-days[i-1])/(days[i]-days[i-1]));
    return v[n-1];
}
struct Likelihood{
    const Data& d;Model M;Curve curve;
    vector<double> scales,consts;
    Likelihood(const Data& D,const Model& m,double h=.045):d(D),M(m),curve(d,h){
        for(const auto& o:d.obs){
            double e=o.band==4?.25:.14;
            double s=hypot(o.e,M.errscale*e*abs(o.y));
            scales.push_back(1./s);
            // normalized Student-t with four degrees of freedom
            consts.push_back(log(.375/s));
        }
    }
    Result operator()(const Vec& u,vector<double>* pred=nullptr){
        Physical p(M,u);curve.solve(p);
        double dist=sq(53.2/p.D),ha=d.f14*pow(10.,-.4*p.ebv*d.aha);
        double res[2][19]={};
        Result out;
        static const double tT[]={35.,120.,430.,1200.},tH[]={60.,450.,1350.};
        double last=-1,L=0,logT=0,H=0,C=0,echo=0,dtemp=0;
        for(size_t j=0;j<d.obs.size();j++){
            auto& o=d.obs[j];int b=o.band;
            if(b>=5&&!M.ir)continue;
            double t=o.t;
            if(t!=last){
                L=curve.lum[curve.idx[j]]*dist*(1.-p.frac);
                logT=anchor(t,p.lT,tT,4);H=L*exp(anchor(t,p.lH,tH,3));C=L-H;last=t;
            }
            double f;
            if(b==4)f=H*ha;
            else{
                f=C*d.response(b,logT,p.ebv);
                if(b<4)f+=d.line[b]*H*ha;
                if(b==0)f+=p.host;
                if(b>=5){
                    if(b==5){
                        double a=curve.integ[curve.idx[j]]-curve.integral(t-p.width);
                        double z=curve.integral(t-p.lag)-curve.integral(t-p.lag-p.wide);
                        echo=p.frac*dist*(p.near*a/p.width+(1.-p.near)*z/p.wide);
                        dtemp=clamp(log(p.Td)-p.q*log(t/518.),log(80.),log(1800.));
                    }
                    f+=echo*d.response(b,dtemp,0.,true);
                }
            }
            if(pred)pred->push_back(f);
            if(b<5)out.by[b]+=consts[j]-2.5*log1p(.25*sq((f-o.y)*scales[j]));
            else res[b-5][o.index]=f-o.y;
        }
        if(M.ir)for(int b=0;b<2;b++){
            const auto& W=d.whit[b+(M.mode==3?2:0)];
            for(int i=0;i<19;i++){
                double z=0.;for(int j=0;j<=i;j++)z+=W[i][j]*res[b][j];
                out.by[5+b]+=log(W[i][i]/SQRT2PI)-.5*z*z;
            }
        }
        out.ll=accumulate(out.by.begin(),out.by.end(),0.);
        if(!isfinite(out.ll))throw runtime_error("nonfinite log likelihood");
        return out;
    }
};

