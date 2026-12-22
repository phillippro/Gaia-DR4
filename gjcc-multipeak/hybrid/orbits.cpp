// C++17 local eccentric Keplerian fit for two Gaia AL candidate periods.
// In centered coordinates L=E-M0, L-k sin L-h cos L=2 pi f t where
// (k,h)=e(cos M0,sin M0). Four independent linear sky coefficients for
// cos L and sin L span the same space as Thiele-Innes plus the two offsets.
#include <algorithm>
#include <array>
#include <cmath>
#include <vector>
#include <limits>
using std::abs;
namespace {
constexpr double pi2=6.283185307179586476925286766559,emax=.93;
constexpr int cols=13;
inline double sq(double a){return a*a;}
inline double dot(const double* __restrict a,const double* __restrict b,int n){
    double r=0;
    for(int i=0;i<n;i++)r+=a[i]*b[i];
    return r;
}
inline double proj(double* __restrict a,const double* __restrict b,int n){
    double c=dot(a,b,n);
    for(int i=0;i<n;i++)a[i]-=c*b[i];
    return c;
}
struct Pt{double f,k,h;};
struct Matrix {
    int n; std::vector<double> a;
    Matrix(int rows,int n):n(n),a(rows*n){}
    double *operator[](int i){return a.data()+n*i;}
};
bool linear(double a[][cols],double *b,int n){
    // Symmetric positive definite normal matrix.
    for(int j=0;j<n;j++){
        for(int k=0;k<=j;k++){
            double v=a[j][k];
            for(int r=0;r<k;r++)v-=a[j][r]*a[k][r];
            if(k==j){if(!(v>1.e-13))return false; a[j][j]=std::sqrt(v);}
            else a[j][k]=v/a[k][k];
        }
        for(int r=0;r<j;r++)b[j]-=a[j][r]*b[r];
        b[j]/=a[j][j];
    }
    for(int j=n-1;j>=0;j--){
        for(int r=j+1;r<n;r++)b[j]-=a[r][j]*b[r];
        b[j]/=a[j][j];
    }
    return true;
}
struct Work{
    int n,d;
    double span,mid; std::vector<int> start;
    Matrix q,w,jac;
    std::vector<double> t,s,c,wt,res0,res,sl,cl,fac,phase;
    double chi0=0,press0=0,chi=0,cond=0,hi=0,lo=0;
    Work(int n,const double *a):n(n),q(cols,n),w(9,n),jac(3,n),t(n),s(n),c(n),wt(n),res0(n),res(n),sl(n),cl(n),fac(n),phase(n){
        mid=(a[5*(n-1)]+a[0])/2;
        span=(a[5*(n-1)]-a[0])*365.25;
        for(int i=0;i<n;i++){
            double yr=a[5*i],ps=a[5*i+1],p=a[5*i+2],u=wt[i]=1/a[5*i+3];
            t[i]=(yr-mid)*365.25/span;
            s[i]=std::sin(ps)*u; c[i]=std::cos(ps)*u;
            if(!i || (yr-a[5*i-5])*365.25>4) start.push_back(i);
            q[0][i]=s[i]; q[1][i]=c[i]; q[2][i]=t[i]*s[i]; q[3][i]=t[i]*c[i]; q[4][i]=p*u;
            q[5][i]=std::cos(3*ps)*u; q[6][i]=std::sin(3*ps)*u;
            q[7][i]=std::cos(5*ps)*u; q[8][i]=std::sin(5*ps)*u;
        }
        start.push_back(n);
        for(int h=0;h<9;h++){
            for(int r=0;r<2;r++)for(int k=0;k<h;k++)proj(q[h],q[k],n);
            double norm=std::sqrt(dot(q[h],q[h],n));
            if(!(norm>1e-12))throw 1;
            for(int i=0;i<n;i++)q[h][i]/=norm;
            std::copy(q[h],q[h]+n,w[h]);
        }
    }
    // Press for linear refits at fixed nonlinear orbit, deleting one visit at a time.
    double press(int m,double *r){
        double ans=0;
        for(size_t g=1;g<start.size();g++){
            int i=start[g-1],end=start[g],b=end-i;
            double A[cols][cols],v[cols];
            if(b<=m){
                for(int l=0;l<b;l++){
                    v[l]=r[i+l];
                    for(int j=0;j<=l;j++){
                        double x=(j==l);
                        for(int k=0;k<m;k++)x-=q[k][i+l]*q[k][i+j];
                        A[l][j]=x;
                    }
                }
                if(!linear(A,v,b))return 1.e30;
                ans+=dot(v,v,b);
            }else{
                for(int l=0;l<m;l++){
                    v[l]=dot(q[l]+i,r+i,b);
                    for(int j=0;j<=l;j++)A[l][j]=(l==j)-dot(q[l]+i,q[j]+i,b);
                }
                if(!linear(A,v,m))return 1.e30;
                for(;i<end;i++){
                    double x=r[i];for(int k=0;k<m;k++)x+=q[k][i]*v[k];
                    ans+=x*x;
                }
            }
        }
        return ans;
    }
    void baseline(int branch,const double*y){
        d=branch?9:5;
        for(int j=0;j<d;j++)std::copy(w[j],w[j]+n,q[j]);
        for(int i=0;i<n;i++)res0[i]=y[i]*wt[i];
        for(int j=0;j<d;j++)proj(res0.data(),q[j],n);
        chi0=dot(res0.data(),res0.data(),n); press0=press(d,res0.data());
    }
    double fit(Pt p,bool detail=false){
        double e=std::hypot(p.k,p.h);
        for(int i=0;i<n;i++){
            double m=pi2*p.f*t[i],l=m,si,co;
            // Monotone generalized eccentric longitude, safeguarded Newton.
            if(e>0){
                double lower=m-e,upper=m+e;
                for(int it=0;it<40;it++){
                    si=std::sin(l);co=std::cos(l);
                    double z=l-m-p.k*si-p.h*co;
                    if(abs(z)<2.e-13)break;
                    if(z>0)upper=l;else lower=l;
                    double next=l-z/(1.-p.k*co+p.h*si);
                    l=(next>lower&&next<upper)?next:(lower+upper)*.5;
                }
            }
            co=cl[i]=std::cos(l);si=sl[i]=std::sin(l);
            fac[i]=1./(1.-p.k*co+p.h*si);
            q[d][i]=s[i]*co;q[d+1][i]=c[i]*co;
            q[d+2][i]=s[i]*si;q[d+3][i]=c[i]*si;
        }
        std::copy(res0.begin(),res0.end(),res.begin());
        double R[4][4]={},b[4],maxnorm=0,minnorm=1.e100;
        for(int j=0;j<4;j++){
            double*x=q[d+j];double orig=dot(x,x,n);
            for(int k=0;k<d;k++)proj(x,q[k],n);
            for(int k=0;k<j;k++)R[k][j]=proj(x,q[d+k],n);
            double norm=std::sqrt(dot(x,x,n));
            if(!(norm>1e-10*std::sqrt(orig)))return 1.e100;
            R[j][j]=norm;maxnorm=std::max(maxnorm,std::sqrt(orig));minnorm=std::min(minnorm,norm);
            for(int i=0;i<n;i++)x[i]/=norm;
            b[j]=proj(res.data(),x,n);
        }
        chi=dot(res.data(),res.data(),n);cond=minnorm/maxnorm;
        if(detail){
            for(int j=3;j>=0;j--){
                for(int k=j+1;k<4;k++)b[j]-=R[j][k]*b[k];
                b[j]/=R[j][j];
            }
            for(int i=0;i<n;i++){
                double v=((s[i]*b[2]+c[i]*b[3])*cl[i]-(s[i]*b[0]+c[i]*b[1])*sl[i])*fac[i];
                jac[0][i]=v*(pi2*t[i]);jac[1][i]=v*sl[i];jac[2][i]=v*cl[i];
            }
            for(int j=0;j<3;j++)for(int k=0;k<d+4;k++)proj(jac[j],q[k],n);
        }
        return chi;
    }
    void normal(double A[][cols],double *v){
        for(int i=0;i<3;i++){
            v[i]=dot(jac[i],res.data(),n);
            for(int j=0;j<=i;j++)A[i][j]=dot(jac[i],jac[j],n);
        }
    }
    void bound(Pt &p){
        p.f=std::clamp(p.f,lo,hi);
        double e=std::hypot(p.k,p.h);if(e>emax){p.k*=emax/e;p.h*=emax/e;}
    }
    void opt(Pt &p){
        // Gauss-Newton for the three nonlinear coordinates after linear projection.
        double lam=.01;
        for(int i=0;i<12;i++){
            double old=fit(p,true);
            bool accepted=false;
            for(int j=0;j<5;j++){
                double A[cols][cols],v[3];normal(A,v);
                for(int k=0;k<3;k++)A[k][k]+=lam*(A[k][k]+1.e-9);
                if(!linear(A,v,3))return;
                double fac=std::max({1.,abs(v[0])/.20,std::hypot(v[1],v[2])/.45});
                Pt next{p.f+v[0]/fac,p.k+v[1]/fac,p.h+v[2]/fac};bound(next);
                double value=fit(next);
                if(value<old){
                    p=next;lam=std::max(1.e-6,lam*.3);accepted=true;
                    if(old-value<1.e-7*(old+1))return;
                    break;
                }
                lam*=8;
                // Rebuild old residual. Jacobian still belongs to p.
                if(j<4)fit(p);
            }
            if(!accepted)return;
        }
    }
    void solve(double period,double *out){
        double f0=span/period;
        lo=std::max(f0-.45,std::max(.60*f0,span/6500.));
        hi=std::min(f0+.45,std::min(1.45*f0,span/7.));
        Pt p{f0,0,0};
        double best=fit(p);
        for(int j=0;j<7;j++){
            double m=j*pi2/7;
            Pt next{f0,.55*std::cos(m),.55*std::sin(m)};
            double now=fit(next);
            if(now<best){p=next;best=now;}
        }
        if(best>=1.e99)throw 2;
        opt(p);
        // Compare with neighbouring periods displaced by 6%, holding e and M0 fixed.
        double other=1.e100;
        for(double factor:{.94,1.06}){
            Pt trial=p;trial.f=p.f/factor;
            other=std::min(other,fit(trial));
        }
        if(fit(p,true)>=1.e99)throw 3;
        double gain=std::max(0.,chi0-chi),rchi=chi/(n-d-7.);
        double outlier=0,robust=0,vmax=0,energy=0;
        for(size_t j=1;j<start.size();j++){
            double eng=0;
            for(int i=start[j-1];i<start[j];i++){
                outlier=std::max(outlier,abs(res[i]));
                robust+=std::min(25.,sq(res0[i]))-std::min(25.,sq(res[i]));
                eng+=sq(res0[i]-res[i]);
                phase[i]=t[i]*p.f-std::floor(t[i]*p.f);
            }
            vmax=std::max(vmax,eng);energy+=eng;
        }
        std::sort(phase.begin(),phase.end());
        double pg=1.+phase[0]-phase.back();
        for(int j=1;j<n;j++)pg=std::max(pg,phase[j]-phase[j-1]);
        double A[cols][cols],v[3];
        normal(A,v);v[0]=1.;v[1]=v[2]=0.;
        double sigp=linear(A,v,3)?std::min(1.e3,std::sqrt(std::max(v[0],0.)*std::max(1.,rchi))/p.f):1.e3;
        double press1=press(d+4,res.data());
        double cv=press0>1.e-14 && press0<1.e29?std::max(-20.,1.-press1/press0):-20.;
        double per=span/p.f,e=std::hypot(p.k,p.h);
        double ph=std::atan2(p.h,p.k)-pi2*(mid*365.25/per);
        ph-=pi2*std::floor(ph/pi2);
        double boundary=(e>=emax-.001||p.f<=lo+.0001||p.f>=hi-.0001);
        const double result[]={per,gain,e,rchi,ph,std::sqrt(gain/std::max(1.,rchi)),
              std::clamp(other-chi,-1.e12,1.e12),cv,outlier,boundary,pg,cond,sigp,
              vmax/std::max(energy,1.e-20),robust,chi0/(n-d)};
        static_assert(sizeof(result)/sizeof(double)==16);
        std::copy(result,result+16,out);
    }
};
}
extern "C" int refine_peaks(int n,int b,const double *a,const double* y,const double* pk,double *out){
    try{
        Work fit(n,a);
        for(int i=0;i<b;i++)for(int k=0;k<2;k++){
            fit.baseline(k,y+i*n);
            fit.solve(pk[2*i+k],out+16*(2*i+k));
        }
        return 0;
    }catch(int e){return e;}catch(...){return 99;}
}
