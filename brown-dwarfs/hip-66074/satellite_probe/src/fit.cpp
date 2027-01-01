// Joint orbit likelihood. See orbit.hpp for the state construction.
#include "orbit.hpp"
#include <thread>
#include <atomic>
namespace hier {
constexpr int N=400,K=11,NR=200,NP=30,NOUT=80;
struct Coef {int i,j;double a;};
struct Mat {
    double ld,M[K*N],L[K*K];
    std::vector<Coef> W;
    void read(int n,const double*x){
        ld=*x++;
        std::copy_n(x,n*K,M);x+=n*K;
        std::copy_n(x,K*K,L);x+=K*K;
        W.clear();
        for(int i=0;i<n;i++)
            for(int j=0;j<=i;j++)if(std::abs(x[n*i+j])>1.e-15)W.push_back({i,j,x[n*i+j]});
    }
    double chisq(int n,const double*y,double*out)const{
        double z[N]={};double v=0.;
        for(auto&r:W)z[r.i]+=r.a*y[r.j];
        for(int i=0;i<n;i++)v+=sq(z[i]);
        if(out)std::copy_n(z,n,out);
        return v;
    }
};
struct AST {int kind;double t,u,v,pf,col,y;Vec obs;};
struct RV {int j,k;double t,y,s,bis;};
struct Profile{
    int n=0,dim=21;
    double Q[21*22],y[63],S[63*63];
    void init(const double*p){
        n=int(*p++);dim=n<0?20:21;n=std::abs(n);
        if(n!=1&&n!=3)throw 1;
        std::copy_n(p,21*22,Q);p+=21*22;
        // A negative tag denotes one or two unselected nights.
        if(dim==20 && std::all_of(Q+19*22,Q+20*22,[](double x){return x==0.;}))dim=19;
        std::copy_n(p,21*n,y);p+=21*n;
        std::copy_n(p,21*n*21*n,S);
    }
    // Fully correlated Gaussian contrasts of velocity minus the inferred
    // shape response. The covariance changes with that response.
    double ll(const double*pred,const double*p,double*chi)const{
        double h[3]={1.,-p[25],-p[26]},F[21][21],sum=0.,quad=0.,b[21]={};
        for(int i=0;i<dim;i++){
            double d=0.;
            for(int m=0;m<n;m++)d+=h[m]*y[m*21+i];
            for(int l=0;l<22;l++)d-=Q[i*22+l]*pred[l];
            for(int j=0;j<=i;j++){
                double x=(i==j)?sq(p[22]):0.;
                for(int u=0;u<n;u++)for(int v=0;v<n;v++)x+=h[u]*h[v]*S[(21*u+i)*(n*21)+21*v+j];
                for(int l=0;l<j;l++)x-=F[i][l]*F[j][l];
                if(j==i){
                    if(!(x>0.))return BAD;
                    sum+=std::log(x);F[i][i]=std::sqrt(x);
                    b[i]=d/F[i][i];quad+=sq(b[i]);
                }else{
                    F[i][j]=x/F[j][j];d-=F[i][j]*b[j];
                }
            }
        }
        if(chi)*chi=quad;
        return -.5*(sum+quad);
    }
};
struct Config {
    int n=0,nrv=0,ncal=0;
    bool cd;
    double b0[K],H[N*K],sig_kpic=0.,qmax=.35;
    bool kp_absolute=false;
    int diagnostic=0;
    AST a[N];RV r[NR];Rot R;
    Mat maps[16];Profile prof;
    void init(bool iscd,int na,int nv,int nc,double sigkp,const double*g,const double*mats,
              const double* B,const double*H0,const double*rot,const double*vel,int nshape,const double*profile){
        cd=iscd;n=na;nrv=nv;ncal=nc;sig_kpic=sigkp;
        R.load(rot);std::copy_n(B,K,b0);std::copy_n(H0,n*K,H);
        for(int i=0;i<n;i++,g+=10)a[i]={int(g[0]),g[1],g[2],g[3],g[4],g[5],g[6],{g[7],g[8],g[9]}};
        for(int i=0;i<ncal;i++,mats+=1+K*n+K*K+n*n)maps[i].read(n,mats);
        for(int i=0;i<nrv;i++,vel+=6)r[i]={int(vel[0]),int(vel[1]),vel[2],vel[3],vel[4],vel[5]};
        prof.n=0;if(nshape)prof.init(profile);
    }
    // Direction in the native tangent frame including annual parallax.
    // For an external plate pf is the corresponding projected observer
    // position with negative sign. Relative positions use a common observer.
    void astrometry(const Joint&w,const double*b,bool full,double*res,const double*over=nullptr)const{
        auto&q=w.q;
        for(int i=0;i<n;i++){
            auto&d=a[i];int k=d.kind;
            if(over){res[i]=d.y-over[i]-((k<2)?d.col*b[5*k+4]:0.);continue;}
            if(k==2){
                Vec A=w.eval(0,d.t,response(q,0,k,diagnostic),full).r-d.obs;
                Vec B=w.eval(1,d.t,response(q,1,k,diagnostic),full).r-d.obs;
                res[i]=d.y-MAS*((B.x*d.u+B.y*d.v)/B.z-(A.x*d.u+A.y*d.v)/A.z);
            }else{
                int j=(k==3?1:k);
                double light=response(q,j,k,diagnostic);
                auto h=q.rot[j].to(w.eval(j,d.t,light,full).r);
                res[i]=d.y-(h.x*d.u+h.y*d.v+d.pf)*MAS/(h.z-d.obs.z)-d.col*b[5*j+4];
            }
        }
    }
    double velocities(const Joint&w,const double*p,bool full,double*out,double*model,const double*over=nullptr)const{
        double a[5]={},b[5]={},c[5]={},ld[5]={},mean[5]={},z[22],kp[2]={};int counts[7]={};
        for(int i=0;i<nrv;i++){
            auto&v=r[i];int k=v.k;
            double h=over?over[i]:w.rv(v.j,v.t,full);
            if(model)model[i]=h;
            if(k==6)kp[v.j]+=h;
            else if(k==5)z[counts[k]]=h;
            else{
                double e2=sq(v.s)+sq(p[20+k]),inv=1./e2;
                double offset=(k==0||(cd&&k==1))?0.:p[2];
                double u=(v.y+offset)-h-(cd&&k==1?p[29]*v.bis:0.);
                a[k]+=inv;b[k]+=u*inv;c[k]+=u*u*inv;ld[k]+=std::log(e2);mean[k]=offset;
            }
            counts[k]++;
        }
        double ll=0.;
        for(int k=0;k<5;k++){
            if(!counts[k])continue;
            // The Gaia RV zero point is uncertain. SPIRou is an
            // independent absolute scale. Relative offsets integrate flat.
            double sig=(k==0?700.:((cd&&k==1)?1500.:0.));
            if(sig>0.){a[k]+=1./sq(sig);ld[k]+=2.*std::log(sig);}
            double v=c[k]-b[k]*b[k]/a[k],lv=-.5*(v+ld[k]+std::log(a[k]));
            ll+=lv;
            if(out){out[k]=v;out[5+k]=b[k]/a[k]-mean[k];out[10+k]=lv;}
        }
        if(prof.n){
            if(counts[5]!=22)return BAD;
            double v=0.,u=prof.ll(z,p,&v);ll+=u;
            if(out){out[2]=v;out[12]=u;}
        }
        if(counts[6]){
            double y=kp[1]/40.-kp[0]/3.;
            double var=sq(100.)+sq(sig_kpic);
            double v=sq(y-710.)/var;
            double lv=-.5*(v+std::log(var));
            if(kp_absolute){
                // Wang+ 8.4, A=32.28(3), B=32.99(10) km/s. Retain
                // the covariance induced by forming B-A, replace the
                // one-dimensional contrast density by the joint one.
                double va=sq(30.)+sq(700.),cross=-sq(30.);
                var+=sq(30.);
                double conditional=va-sq(cross)/var;
                double offset=kp[0]/3.-32280.-cross*(y-710.)/var;
                v=sq(y-710.)/var+sq(offset)/conditional;
                lv=-.5*(v+std::log(var*conditional));
            }
            ll+=lv;
            if(out){out[15]=y;out[16]=v;out[17]=lv;}
        }
        return ll;
    }
    // Mode 0: an approximate, analytically compressed proposal.
    // Mode 1: the exact pulled-back likelihood at a conditional draw.
    // Mode 2: the exact density at directly supplied astrometric parameters.
    // Mode 3: use external (e.g. direct N-body) predictions with those parameters.
    double score(const double*p,const double*z,int mode,double*out,double*details,const double*over)const{
        if(out)std::fill_n(out,NOUT,0.);
        int ic=int(p[27]);
        if(ic>=ncal||ic<0)return BAD;
        Input q;
        if(!q.setup(p,cd,R)||(cd&&q.o[1].second>qmax*q.o[1].primary))return BAD;
        auto&m=maps[ic];
        double res[N],b[K],add=0.;
        bool full=mode>0;
        if(mode<2){
            Joint trial(q,b0);
            astrometry(trial,b0,false,res);
            for(int k=0;k<K;k++){
                double x=b0[k];
                for(int i=0;i<n;i++)x+=m.M[k*n+i]*res[i];
                b[k]=x;
            }
            if(!full){
                for(int i=0;i<n;i++)for(int j=0;j<K;j++)res[i]-=H[i*K+j]*(b[j]-b0[j]);
            }else{
                for(int k=0;k<K;k++){
                    for(int j=0;j<=k;j++)b[k]+=m.L[k*K+j]*z[j];
                    add+=.5*z[k]*z[k];
                }
            }
        }else std::copy_n(z,K,b);
        if(!(b[10]>10.&&b[10]<80.))return BAD;
        Joint sys(q,b);
        double lp=sys.prior(full,out?out+7:nullptr);
        if(lp<-1.e75&&!out)return BAD;
        if(full)astrometry(sys,b,true,res,mode==3?over:nullptr);
        double chi=m.chisq(n,res,details?details+n:nullptr);
        if(details)std::copy_n(res,n,details);
        double lv=velocities(sys,p,full,out?out+58:nullptr,details?details+2*n:nullptr,mode==3?over+n:nullptr);
        double ls=m.ld-.5*chi;
        double result=lp+ls+lv+add;
        if(out){
            out[0]=result;out[1]=lp;out[2]=ls;out[3]=lv;
            out[4]=chi;out[5]=add;out[6]=m.ld;
            std::copy_n(b,K,out+47);
            out[76]=sys.a[0].outer.curve(1.).r.len();
            out[77]=q.o[0].mass;out[78]=q.o[1].mass;out[79]=q.btime;
        }
        return std::isfinite(result)?result:BAD;
    }
};
Config cfg;
}
using namespace hier;
extern "C"{
void configure(double cap,int kpabsolute){cfg.qmax=cap;cfg.kp_absolute=kpabsolute;cfg.diagnostic=0;}
void diagnostic_channel(int mask){cfg.diagnostic=mask;}
int load_data(int cd,int n,int nr,int nc,double sigkp,const double*g,const double*mats,const double*b,
        const double*h,const double*rot,const double*rv,int np,const double*profile){
    if(n>N||nr>NR||nc>16||n<=0||nr<=0)return 0;
    try{cfg.init(cd,n,nr,nc,sigkp,g,mats,b,h,rot,rv,np,profile);}
    catch(...){return 0;}
    return 1;
}
void evaluate(int n,int threads,int mode,const double*p,const double*z,double*y,double*out,double*details,const double*over){
    int size=2*cfg.n+cfg.nrv,sz=cfg.n+cfg.nrv;
    auto run=[&](int t){
        for(int j=n*t/threads;j<n*(t+1)/threads;j++){
            y[j]=cfg.score(p+NP*j,z?z+K*j:nullptr,mode,out?out+NOUT*j:nullptr,
                           details?details+size*j:nullptr,over?over+sz*j:nullptr);
        }
    };
    if(threads<=1){threads=1;run(0);return;}
    std::vector<std::thread>workers;
    for(int k=1;k<threads;k++)workers.emplace_back(run,k);
    run(0);
    for(auto&k:workers)k.join();
}
}
