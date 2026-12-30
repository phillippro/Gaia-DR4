// Shared Gaia parallax, two independent absolute host signals, optional
// B-minus-A astrometry and A velocities. Angles in mas, days from J2017.5.
// The 11-column physical orbit and the 15/19-column short-arc approximation
// use the same Gaussian integration and the same normalized t correction.
#include "../resolved/both.cpp"
namespace pairs {
using namespace two;
struct Datum {
    double t,e,n,y,s,pf,colour,b,d,linked,inflate;
};
struct Vel{double t,y,s;int group;};
constexpr int MAX=640;
struct Joint {
    int ng,ni,nr,layout,law,nzero;
    vector<Datum> obs;
    vector<Vel> rv;
    int nc=0,ntail=0;
#ifdef BD_ABS_PLATES
    // Optional dense inverse Cholesky for a separate instrument. The
    // input tail has unit scale, no Gaia jitter, and no attitude links.
    vector<double> plate;
    double plate_logdet=0.;
#endif
    vector<double> aux;  // low-rank Gaussian errors with unit-normal coefficients
    // meta: mass limits, two satellite mass scales (solar), correlation
    // covariance in mas^2 and widths of the outer curvature priors.
    double meta[12];
    Joint(int g,int i,int r,int l,int t,const double* a,const double* v,const double* m):
        ng(g),ni(i),nr(r),layout(l),law(t),nzero(0){
        for(int j=0;j<g+i;++j,a+=11)
            obs.push_back({a[0],a[1],a[2],a[3],a[4],a[5],a[6],a[7],a[8],a[9],a[10]});
        for(int j=0;j<r;++j,v+=4){
            rv.push_back({v[0],v[1],v[2],int(v[3])});
            nzero=max(nzero,int(v[3])+1);
        }
        copy_n(m,12,meta);
    }
    inline double rvscore(const Signal& sa,bool ap,const double* p,double* o)const{
        if(!nr)return 0.;
        double h[10]{},m[10]{},s[10]{};
        double score=-.5*(nr-nzero)*LOG2PI;
        for(auto& r:rv){
            int j=r.group;
            double u=r.y-(ap?sa.speed(r.t)*KV:0.);
            double w=1./(r.s*r.s+p[49+j]*p[49+j]);
            h[j]+=w;m[j]+=w*u;s[j]+=w*u*u;
            score+=.5*log(w);
        }
        for(int j=0;j<nzero;++j){
            score-=.5*(log(h[j])+s[j]-m[j]*m[j]/h[j]);
            o[52+j]=m[j]/h[j];
        }
        return score;
    }
#ifdef BD_EXTRA_PAIR
#include "../extended/velocities.h"
#ifdef BD_ANCHOR_PAIR
#include "../extended/trend.h"
#endif
#endif
    template<int K,int M=0>
    double score(const double* p,int model,double* o)const{
        constexpr bool close=(K==11);
        constexpr int L=K+M;
        using Row=array<double,L+1>;
        const bool ap=model&1,bp=model&2;
        const double q=p[3],f=close?q/(1.+q):0.;
        Orbit orb(p[0]*Y,p[1],p[2]);
        Signal a(p+14),b(p+21);
        if(obs.size()+L-11>MAX || nzero>10)return bad;
#ifndef BD_EXTRA_PAIR
        if(nzero&&close)return bad;
#endif
        // For a circularly uninformative short arc, proper Gaussian priors
        // on each absolute acceleration / jerk are extra normalized rows.
        int nt=ng+ni+L-11;
        double det=-.5*(nt-L)*LOG2PI;
        Row X[MAX];double var[MAX],expand[MAX];
        for(int j=0;j<ng+ni;++j){
            const Datum& r=obs[j];
            bool im=j>=ng,B=r.b>.5;
            double tau=r.t/Y,x=1.,y=tau,dx,dy;
            if(close)orb.get(r.t,x,y,dx,dy);
            double m=r.d*(im?1.:(r.b-f)),t=r.d*tau;
            double s=0.;
            if(ap&&(im||!B))s+=r.d*(im?-1.:1.)*a.sky(r.t,r.e,r.n);
            if(bp&&(im||B))s+=r.d*b.sky(r.t,r.e,r.n);
            double E=im?0.:r.e,N=im?0.:r.n;
            Row& R=X[j];
            R={E,N,E*t,N*t,B?0.:r.colour,B?r.colour:0.,r.pf*r.d+(close?0.:s),
               r.e*m*x,r.e*m*y,r.n*m*x,r.n*m*y};
            if(!close) for(int h=0;h<2;++h){
                double F=.5*tau*tau*(im?(h?1.:-1.):(int(B)==h));
                R[11+h*2]=F*r.e;R[12+h*2]=F*r.n;
                if(K==19){
                    R[15+h*2]=F*r.e*tau/3.;R[16+h*2]=F*r.n*tau/3.;
                }
            }
            // Order the nuisance coefficients first, so that in a Gaussian
            // run the original marginal orbital draw only needs K variables.
            if constexpr(M>0){
                for(int k=K-1;k>=0;--k)R[k+M]=R[k];
                for(int k=0;k<M;++k)R[k]=aux[M*j+k]; 
            }
            R[L]=r.y-(close?s:0.);
            double v=r.s*r.s;
            if(j<ng-ntail)v+=p[4+B]*p[4+B];
            var[j]=v;
            if(!im&&law)v+=r.inflate*r.inflate;
            if(!im&&r.linked>0){
#ifdef BD_DOUBLE_SOURCE
                // DIPD sensitivity only. Correlate the two *jitter*
                // terms, preserving the common attitude covariance.
                if(law||!close||fabs(p[11])>=1.)return bad;
                double H=(meta[4]+p[11]*p[4]*p[5])*expand[j-1];
#else
                double H=meta[4]*expand[j-1];
#endif
                v-=H*H;
                if(!(v>0.))return bad;
                for(int k=0;k<=L;++k)R[k]-=H*X[j-1][k];
            }
            if(!(v>0.))return bad;
            double w=1./sqrt(v);
            expand[j]=w;det+=log(w);
            for(auto& z:R)z*=w;
        }
#ifdef BD_ABS_PLATES
        if(!plate.empty()){
            if(ni||law||close||!ntail||int(plate.size())!=ntail*ntail)return bad;
            det+=plate_logdet;
            // Traverse backwards so earlier rows still have raw values.
            for(int j=ntail-1;j>=0;--j){
                int q=ng-ntail;
                Row R={};
                for(int i=0;i<=j;++i){
                    double w=plate[j*ntail+i];
                    if(w==0.)continue;
                    for(int l=0;l<=L;++l)R[l]+=w*X[q+i][l];
                }
                X[q+j]=R;
            }
        }
#endif
        for(int j=11;j<K;++j){
            Row& R=X[ng+ni+j-11];R={};
            double w=1./meta[5+(j-11)/2];
            R[M+j]=w;det+=log(w);
        }
        for(int j=0;j<M;++j){
            Row& R=X[ng+ni+K-11+j];R={};R[j]=1.;
        }
        // Whitened Gaussian normal equations. H ends as a triangular square
        // root and its transformed right hand side. Compute RSS explicitly.
        double H[L][L+1]{};
#ifdef BD_EXTRA_PAIR
        // Long outer periods over a short arc can nearly duplicate
        // the two linear proper-motion columns. Use an orthogonal
        // reduction for close systems. Positive diagonals keep the
        // previous conditional-draw convention. X remains unmodified
        // for the independent residual calculation below.
        if(close) {
            double U[L+1][MAX];
            for(int k=0;k<=L;++k)
                for(int i=0;i<nt;++i)U[k][i]=X[i][k];
            for(int j=0;j<L;++j){
                double h=0.;
                for(int i=j;i<nt;++i)h+=U[j][i]*U[j][i];
                if(!(h>1.e-18))return bad;
                double rho=sqrt(h),s=copysign(1.,U[j][j]);
                H[j][j]=rho; det-=log(rho);
                U[j][j]+=s*rho;
                double beta=1./(s*rho*U[j][j]);
                for(int k=j+1;k<=L;++k){
                    double v=0.;
                    for(int i=j;i<nt;++i)v+=U[j][i]*U[k][i];
                    v*=beta;
                    for(int i=j;i<nt;++i)U[k][i]-=v*U[j][i];
                    H[j][k]=-s*U[k][j];
                }
            }
        } else
#endif
        {
        for(int i=0;i<nt;++i){
            const auto& r=X[i];
            for(int j=0;j<L;++j){
                if(r[j]==0.)continue;
                for(int k=j;k<=L;++k)H[j][k]+=r[j]*r[k];
            }
        }
        for(int j=0;j<L;++j){
            if(!(H[j][j]>1.e-18))return bad;
            double w=1./sqrt(H[j][j]);det+=log(w);
            for(int l=j;l<=L;++l)H[j][l]*=w;
            for(int l=j+1;l<L;++l)
                for(int k=l;k<=L;++k)H[l][k]-=H[j][l]*H[j][k];
        }
        }
        double coeff[L],fit=0.;
        double* beta=coeff+M;
        for(int j=L-1;j>=0;--j){
            double v=H[j][L];
            for(int l=j+1;l<L;++l)v-=H[j][l]*coeff[l];
            coeff[j]=v/H[j][j];
            if(j>=M)o[10+j-M]=coeff[j];
        }
        for(int i=0;i<nt;++i){
            auto& r=X[i];double z=r[L];
            for(int l=0;l<L;++l)z-=r[l]*coeff[l];
            fit+=z*z;
        }
        o[0]=fit;o[1]=det-.5*fit;
#ifdef BD_PROFILE_PAIR
        // The parallax is the only design column that depends on the
        // satellite's physical size for the Gaussian wide-pair model.
        // The marginalized precision is the reciprocal of ||R^-T e_pi||^2.
        if(!close && !law){
            constexpr int b=M+6;
            double z[L]{},v=0.;
            for(int j=b;j<L;++j){
                double a=(j==b);
                for(int k=b;k<j;++k)a-=H[k][j]*z[k];
                z[j]=a/H[j][j];v+=z[j]*z[j];
            }
            o[59]=1./v;
        }
#endif
        if(model&4)return o[1];
        // Draws from the Gaussian proposal need the density ratio of the t
        // model for the corresponding *unwhitened* residuals. Never count a
        // simultaneous cross-component pair twice.
        for(int j=L-1;j>=0;--j){
            double v=H[j][L]+(j>=M?p[30+j-M]:p[60+j]);
            for(int l=j+1;l<L;++l)v-=H[j][l]*coeff[l];
            o[j>=M?30+j-M:62+j]=coeff[j]=v/H[j][j];
        }
        double corr=0.;
        if(law){
            double last=0.;
            for(int i=0;i<ng-ntail;++i){
                auto& r=X[i];double z=r[L];
                for(int l=0;l<L;++l)z-=r[l]*coeff[l];
                corr+=.5*(z*z+LOG2PI)-log(expand[i]);
                if(obs[i].linked>0){
                    double u=z/expand[i]+meta[4]*expand[i-1]*last, v=last/expand[i-1];
                    double d=var[i-1]*var[i]-meta[4]*meta[4];
                    double delta=(u*u*var[i-1]+v*v*var[i]-2.*meta[4]*u*v)/d;
                    corr-=LOG2PI+.5*log(d)+3.*log1p(.25*delta);
                }else if(i+1<ng&&obs[i+1].linked>0)last=z;
                else {
                    double u=z/expand[i];
                    corr+=log(.375)-.5*log(var[i])-2.5*log1p(.25*u*u/var[i]);
                }
            }
        }
        double pi=beta[6],ma=meta[2],mb=meta[3],ax=0.,ci=0.,prior=0.;
        double fa=ap?p[17]/cbrt(ma*pow(p[14]/Y,2)):0.;
        double fb=bp?p[24]/cbrt(mb*pow(p[21]/Y,2)):0.;
        if(close){
            if(pi<1.||pi>200.)return bad;
            double A=beta[7],B=beta[8],C=beta[9],D=beta[10];
            double xx=A*A+C*C,yy=B*B+D*D,xy=A*B+C*D;
            double rr=.5*(xx+yy+hypot(xx-yy,2.*xy));
            ax=sqrt(rr);ci=(A*D-B*C)/rr;
            if(abs(ci)>=1.)return bad;
            double mass=pow(ax/pi,3)/(p[0]*p[0]);
            if(mass<meta[0]||mass>meta[1])return bad;
            ma=mass/(1.+q);mb=mass*q/(1.+q);
            if(ap)fa=p[17]/(pi*cbrt(ma*pow(p[14]/Y,2)));
            if(bp)fb=p[24]/(pi*cbrt(mb*pow(p[21]/Y,2)));
            double lower=.001,upper=p[29];
#ifdef BD_ANCHOR_PAIR
            if(p[13]>0.)lower=p[13];
            if(p[9]>0.)upper=p[9];
#endif
            if((ap&&(fa<lower||fa>upper))||(bp&&(fb<.001||fb>p[29])))return bad;
            prior=log(3./(199.*log(meta[1]/meta[0])*T*T*rr*rr*(1.-ci*ci)))+p[28];
        }
#ifdef BD_EXTRA_PAIR
        double rv=close ? linkedrv(orb,a,ap,p,beta,o) :
#ifdef BD_ANCHOR_PAIR
                 p[11]>0.?trend(a,ap,p,o):
#endif
                 (meta[9]>0.?conditioned(a,ap,p,o):rvscore(a,ap,p,o));
#else
        double rv=rvscore(a,ap,p,o);
#endif
        o[2]=ax;o[3]=ci;o[4]=ma*J;o[5]=mb*J;
        o[6]=fa*ma*J;o[7]=fb*mb*J;o[8]=prior;o[9]=rv;
        o[49]=corr;o[50]=fa;o[51]=fb;
        return o[1]+prior+rv+corr;
    }
};}
extern "C" {
pairs::Joint* ps_create(int g,int i,int r,int l,int law,const double* d,const double* v,const double* m){
    return new pairs::Joint(g,i,r,l,law,d,v,m);
}
void ps_attach(pairs::Joint* s,int naux,int nhip,const double* a){
    s->nc=naux;s->ntail=nhip;
    s->aux.assign(a,a+naux*(s->ng+s->ni));
}
double ps_eval(const pairs::Joint* s,const double* p,int h,double* o){
    if(s->nc){
#define RUN_AUX(K,M) if(s->layout==K && s->nc==M) return s->score<K,M>(p,h,o)
        RUN_AUX(11,4);RUN_AUX(11,8);RUN_AUX(11,12);
        RUN_AUX(15,4);RUN_AUX(15,8);RUN_AUX(15,12);RUN_AUX(15,16);
        RUN_AUX(19,4);RUN_AUX(19,8);RUN_AUX(19,12);
#undef RUN_AUX
        return pairs::bad;
    }
    if(s->layout==11)return s->score<11>(p,h,o);
    if(s->layout==15)return s->score<15>(p,h,o);
    if(s->layout==19)return s->score<19>(p,h,o);
    return pairs::bad;
}
#ifdef BD_PROFILE_PAIR
void ps_many(const pairs::Joint* s,int n,const double* p,int h,double* y){
    // Only the Gaussian sky factor enters the ratio. All stellar
    // velocities and any conditioned velocity orbit cancel exactly.
    for(int j=0;j<n;++j,p+=60+s->nc,y+=3){
        double o[100]{};
        y[0]=ps_eval(s,p,h|4,o);
        y[1]=o[16];y[2]=o[59];
    }
}
#endif
void ps_free(pairs::Joint* s){delete s;}
}
