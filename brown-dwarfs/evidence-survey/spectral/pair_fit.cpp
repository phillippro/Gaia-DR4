// Two astrometric tracks, relative positions, two resolved RV series.
// All velocities in m/s. Reference image gives R=B-A. A positive reflex
// is added to the corresponding absolute track and gets the appropriate
// sign (+B,-A) in an image. The barycentres follow a bound wide orbit.
// Normalizations include those of the covariance and orbit proposal.
#include "../lib/orbit.cpp"
namespace pairfit {
constexpr int cap=150;
struct Measurement{double t,x,s;};
struct VelStats{
    double s=0.,z=0.,y=0.,ld=0.;
    void add(double v,double var){s+=1./var;z+=v/var;y+=v*v/var;ld+=std::log(var);}
    double chi()const{return y-z*z/s;}
    double likelihood(int n)const{return -.5*(chi()+ld+std::log(s)+(n-1)*std::log(TWOPI));}
};
#ifdef CD_GENERAL
#if defined(CD_SEGMENTS) || defined(CD_GP)
#define RVControl RegularControl
#include "vrcontrol.h"
#undef RVControl
#ifdef CD_GP
#include "rgp.h"
#else
#include "segments.h"
#endif
#else
#include "vrcontrol.h"
#endif
#endif
#ifdef CD_NOISE
#include "skyerr.h"
#endif
struct Series{
#ifdef CD_NOISE
    SkyError sky;
#endif
#ifdef CD_GENERAL
    RVControl extra;
#endif
    int nh,ng,n,na,nb,g[cap];
    double t[cap],h[cap][5],in[cap][2],obs[cap],Q[cap][cap],F[5][cap],C[5][5];
    double pivot,base,constant,prior,sep[2],pl0,pl1,sms,ss;
    Measurement a[cap],b[cap];
    Series(const double *p){
        nh=int(*p++);ng=int(*p++);n=int(*p++);na=int(*p++);nb=int(*p++);
        assert(n==ng+2*(nh-ng)&&n<=cap&&nb<=cap&&na<=cap);
        pivot=*p++;base=*p++;constant=*p++;prior=*p++;
        sep[0]=*p++;sep[1]=*p++;pl0=*p++;pl1=*p++;sms=*p++;ss=*p++;
        for(int i=0;i<nh;i++)t[i]=*p++;
        for(int i=0;i<ng;i++){g[i]=int(*p++);for(auto &u:in[i])u=*p++;}
        for(int i=0;i<n;i++){obs[i]=*p++;for(auto &u:h[i])u=*p++;}
        for(int i=0;i<n;i++)for(int j=0;j<n;j++)Q[i][j]=*p++;
        for(int i=0;i<5;i++)for(int j=0;j<n;j++)F[i][j]=*p++;
        for(auto &row:C)for(auto &v:row)v=*p++;
        for(int j=0;j<na+nb;j++){Measurement &u=(j<na?a[j]:b[j-na]);u.t=*p++;u.x=*p++;u.s=*p++;}
        assert(*p==41935.);
    }
    // m0,mb0 and the five sky proposal coordinates are standard normals,
    // as are two RV coefficient draws under the analytic conditional.
    double eval(const double *u,int flag,double *out)const{
        bool onA=flag&1,onB=flag&2;
        double mt=sms+.05*u[0],mb=ss+8.*u[1];
        double frac=mb/(mt*MJ),ma=mt-mb/MJ;
        if(!(mt>.12&&mt<.9&&mb>5.&&mb<90.&&frac<.35))return INVALID;
        double d=std::tan(TWOPI*.5*(u[2]-.5)),s=std::tan(TWOPI*.5*(u[3]-.5));
        double depth=24.*d,vz=.22*s,logj=std::log((TWOPI*.5*24.)*(TWOPI*.5*.22))+std::log1p(d*d)+std::log1p(s*s);
        double jb=200.*u[9],ja=30.*std::exp(std::log(1.e4/30.)*u[10]);
        double pb=0.,eb=0.,kl=0.,q=0.,ci=0.,ob=0.,r0=0.,g0=0.,g1=0.,rscale=0.;
        double xrv[cap]={},yrv[cap]={},vB[cap]={},lbc=0.;
        VelStats b0;
#ifdef CD_GENERAL
        const bool nov=(flag&16);
#ifdef CD_GP
        RVControl::White extra(this->extra,nb,u+17+7*int(onA)+7*int(onB),jb);
#endif
        double original[cap],vold[cap],vnew[cap];
        for(int i=0;i<nb;i++)original[i]=b[i].x;
#endif // CD_GENERAL
#ifdef CD_ALTERNATES
        // Matched one/two-frequency and mass-prior tests. The shared sky
        // and A planet model below is unchanged.
        double pin=0.,kin=0.,qin=0.,gin=0.,hin=0.,inner_scale=0.;
        if(onB){
#include "second.h"
#ifdef CD_ASSIGN
            // Index 38 assigns the SAME relative orbit to B (0), A (1)
            // or neither RV channel (2). The sky allocation is independent.
            assert(mass&&!onA);
            if(u[38]>.5){
                for(int i=0;i<nb;i++)vB[i]=0.;
                lbc=extra.profile(b,nb,jb,original);
            }
#endif
#else
#ifdef CD_GENERAL
        if(onB){
            pb=RVControl::period(u[11],flag,logj);eb=.6*u[12];r0=TWOPI*u[13];
            for(int i=0;i<nb;i++){
                double x,y;solve(TWOPI*(b[i].t-base)/pb+r0,eb,0.,y,x);
                double den=1.-eb*x;
                xrv[i]=250.*(1.-eb*eb)*x/den;yrv[i]=250.*std::sqrt(1.-eb*eb)*y/den;
            }
            double c1=u[14],c2=u[15];
            if(!nov)lbc=extra.profile(b,nb,jb,original,xrv,yrv,u+14,&c1,&c2);
            g0=c1*250.;g1=c2*250.;kl=std::hypot(g0,g1);
#else
        if(onB){
            pb=150.*std::pow(200./150.,u[11]);eb=.6*u[12];r0=TWOPI*u[13];
            double m1=0.,m2=0.;
            for(int i=0;i<nb;i++){
                double x,y;
                solve(TWOPI*(b[i].t-base)/pb+r0,eb,0.,y,x);
                double den=1.-eb*x;
                xrv[i]=250.*(1.-eb*eb)*x/den;yrv[i]=250.*std::sqrt(1.-eb*eb)*y/den;
                double v=sq(b[i].s)+sq(jb);b0.add(b[i].x,v);m1+=xrv[i]/v;m2+=yrv[i]/v;
            }
            m1/=b0.s;m2/=b0.s;
            double a11=1.,a12=0.,a22=1.,l1=0.,l2=0.;
            for(int i=0;i<nb;i++){
                double v=sq(b[i].s)+sq(jb),x=xrv[i]-m1,y=yrv[i]-m2;
                a11+=x*x/v;a12+=x*y/v;a22+=y*y/v;l1+=x*b[i].x/v;l2+=y*b[i].x/v;
            }
            double h11=std::sqrt(a11),h21=a12/h11,h22=std::sqrt(a22-h21*h21);
            double w1=l1/h11,w2=(l2-w1*h21)/h22;
            double c2=(w2+u[15])/h22,c1=(w1+u[14]-h21*c2)/h11;
            g0=c1*250.;g1=c2*250.;
            kl=std::hypot(g0,g1);
            lbc=b0.likelihood(nb)+.5*(w1*w1+w2*w2)-std::log(h11*h22);
#endif
            for(int i=0;i<nb;i++)vB[i]=c1*xrv[i]+c2*yrv[i];
            double z=pb*86400./(TWOPI*AU)*std::sqrt(1.-eb*eb);
            double a=std::cbrt(mb/MJ*sq(pb/YR));
            double minfrac=kl*z/a;
            if(minfrac>=1./11.)return INVALID;
            double fc=std::sqrt(1.-sq(11.*minfrac));
            ci=fc*(2.*u[16]-1.);ob=TWOPI*u[17];
            logj+=std::log(fc/prior);
            rscale=z/std::sqrt(1.-ci*ci);
            q=rscale*kl/a;
#endif // CD_ALTERNATES
        }else{
#ifdef CD_GENERAL
            if(!nov)lbc=extra.profile(b,nb,jb,original);
#else
            for(int i=0;i<nb;i++)b0.add(b[i].x,sq(b[i].s)+sq(jb));
            lbc=b0.likelihood(nb);
#endif
        }
        Inner star={};
        if(onA){
            const double *v=u+(onB?18:11);
            double theta[]={std::log(pl0)+v[0]*std::log(pl1/pl0),std::log(.03)+v[1]*std::log(13./.03),
                .8*v[2],2.*v[3]-1.,TWOPI*v[4],TWOPI*v[5],TWOPI*v[6]};
            star.init(theta,true,ma,mb,1.);
        }
        // Linearized transport of the otherwise nonlinear wide orbit. All
        // reflex displacements are kept in AU until multiplied by parallax.
        double rf[cap][2]={},dv[cap],tmp[cap],theta[5]={},pe=44.65;
        V3 r={sep[0],sep[1],pe*depth},v={32.,-5.,pe*vz};
        double rs=r.dot(r),K=TWOPI*TWOPI*mt*pe*pe*pe/(rs*std::sqrt(rs)),D=r.dot(v)/rs,S=v.dot(v)/rs;
        V3 ac=r*(-K),je=(v-r*(3.*D))*(-K),sn=(ac-v*(6.*D)+r*(15.*D*D-3.*(S-K)))*(-K);
        auto put=[&](int i,double x,double y,double p,double *dest){
            double c=i<ng?g[i]-frac:1.;
            x=x*c+rf[i][0]*p;y=y*c+rf[i][1]*p;
            if(i<ng)dest[i]=in[i][0]*x+in[i][1]*y;
            else{dest[2*i-ng]=x;dest[2*i-ng+1]=y;}
        };
        for(int i=0;i<nh;i++){
            // Control masks are channels, not extra physical models.
            // 64 suppresses the B scan term, 128 the image term,
            // 256 moves the same B-A signal to the A absolute coordinates.
            bool image=i>=ng;
            // Higher bits parameterize intermediate likelihoods for the
            // diagnostic B-to-A exchange. A step of 8 moves all of it.
            double lambda=(flag&256)?1.:double(flag>>9)*.125;
            double sg=image?((flag&128)?0.:1.):((flag&64)?0.:g[i]-lambda);
            bool visible=sg!=0.;
            if(onB&&visible){
                double y,x;solve(TWOPI*(t[i]-base)/pb+r0,eb,0.,y,x);
                x=(x-eb)*rscale;y=y*std::sqrt(1.-eb*eb)*rscale;
                double A=g0*x+g1*y,B=(-g1*x+g0*y)*ci;
#ifdef CD_ALTERNATES
                if(pin>0.){
                    double psi=TWOPI*(t[i]-base)/pin;
                    A+=inner_scale*(gin*std::cos(psi)+hin*std::sin(psi));
                    B+=inner_scale*(-hin*std::cos(psi)+gin*std::sin(psi))*ci;
                }
#endif
                rf[i][0]=sg*(std::sin(ob)*A+std::cos(ob)*B);rf[i][1]=sg*(std::cos(ob)*A-std::sin(ob)*B);
            }
            if(onA&&(i>=ng||!g[i])){
                double x,y,z;star.get(t[i]-pivot,x,y,z);
                double sg=i<ng?1.:-1.;
                rf[i][0]+=sg*x;rf[i][1]+=sg*y;
            }
            double dt=(t[i]-pivot)/YR,z=dt*dt;
            V3 G=ac*(z/2.)+je*(z*dt/6.)+sn*(z*z/24.);
            put(i,G.x,G.y,pe,dv);
        }
        for(int i=0;i<n;i++)tmp[i]=obs[i]-dv[i];
#ifdef CD_NOISE
        SkyGLS forecast;
        double offset=forecast.propose(sky,g,u+11+7*int(onA)+7*int(onB),tmp,u+4,theta);
        if(offset<-1.e80)return INVALID;
        logj+=offset;
#else
        for(int i=0;i<5;i++){
            for(int j=0;j<n;j++)theta[i]+=F[i][j]*tmp[j];
            for(int j=0;j<=i;j++)theta[i]+=C[i][j]*u[j+4];
            logj+=.5*sq(u[i+4]);
        }
#endif
        double plx=theta[4],px=theta[0]+sep[0],py=theta[1]+sep[1];
        State R;
        R.r={px/plx,py/plx,depth};R.v={theta[2]/plx,theta[3]/plx,vz};
        if(!(plx>30.&&plx<60.)||!R.init(mt,20.,2000.))return INVALID;
        // Evaluate the true Kepler trajectory, never the Taylor proposal.
        for(int i=0;i<nh;i++){
            double dt=t[i]-pivot,x,y,w;R.get(dt,x,y,w);
            put(i,x*plx-px-theta[2]*dt/YR,y*plx-py-theta[3]*dt/YR,plx,dv);
        }
        double ch=0.;
        for(int i=0;i<n;i++){
            tmp[i]=obs[i]-dv[i];
            for(int j=0;j<5;j++)tmp[i]-=theta[j]*h[i][j];
#ifndef CD_NOISE
            double d0=.5*Q[i][i]*tmp[i];
            for(int j=0;j<i;j++)d0+=Q[i][j]*tmp[j];
            ch+=2.*tmp[i]*d0;
#endif
        }
#ifdef CD_NOISE
        ch=forecast.residual(sky,tmp);
        double lpos=logj+R.logprior(plx)-.5*ch;
#else
        double lpos=constant+logj+R.logprior(plx)-.5*ch;
#endif
        VelStats bs,bf,as;
        for(int i=0;i<nb;i++){
            double x,y,w;R.get(b[i].t-pivot,x,y,w);
            double z=b[i].x-vB[i],err=sq(b[i].s)+sq(jb);
#ifdef CD_GENERAL
            vold[i]=z;vnew[i]=z-(1.-frac)*w;
#else
            bs.add(z,err);bf.add(z-(1.-frac)*w,err);
#endif
        }
        for(int i=0;i<na;i++){
            double x,y,w,j=0.;R.get(a[i].t-pivot,x,y,w);
            if(onA)star.get(a[i].t-pivot,x,y,j);
#ifdef CD_ASSIGN
            if(onB && u[38]>.5 && u[38]<1.5){
                double co,si;
                solve(TWOPI*(a[i].t-base)/pb+r0,eb,0.,si,co);
                j-=((1.-eb*eb)*g0*co+std::sqrt(1.-eb*eb)*g1*si)/(1.-eb*co);
            }
#endif
            as.add(a[i].x+frac*w-j,sq(a[i].s)+sq(ja));
        }
        double la=na?as.likelihood(na):0.;
#ifdef CD_GENERAL
        double corr=nov?0.:(extra.profile(b,nb,jb,vnew)-extra.profile(b,nb,jb,vold));
#else
        double corr=.5*(bs.chi()-bf.chi());
#endif
        if(out){
            int k=0;
            for(double z:{mt,mb,depth,vz,px,py,theta[2],theta[3],plx,R.a,R.e,ch,lpos,lbc,corr,la,ja,jb,pb,eb,kl,q,q*mb,
                         rscale*kl*plx,ci,ob,g0,g1,r0,star.p,star.m,star.alpha*plx,star.e,star.ci,
                         (onA?star.alpha*star.n*AU/86400.*std::sqrt((1.-sq(star.ci))/(1.-sq(star.e))):0.)})out[k++]=z;
            for(int i=ng;i<nh;i++){
                out[k++]=-tmp[2*i-ng];out[k++]=-tmp[2*i-ng+1];
            }
#ifdef CD_NOISE
#ifdef CD_GP
            for(double z:extra.pars)out[k++]=z;
#endif
            for(double z:forecast.pars)out[k++]=z;
#ifdef CD_ALTERNATES
            for(double z:{pin,kin,qin,qin*mb,gin,hin,inner_scale*kin*plx})out[k++]=z;
#endif
#endif
        }
        return lpos+lbc+corr+la;
    }
};
}
extern "C" {
#ifdef CD_NOISE
void two_sky(pairfit::Series *s,const double* p){s->sky.set(s->n,s->ng,p);}
#endif
#ifdef CD_GENERAL
void two_extras(pairfit::Series *s,int m,const double* data){s->extra.set(s->nb,m,data);}
#endif
void* two_init(const double* p){return new pairfit::Series(p);}
void two_free(pairfit::Series* s){delete s;}
double two_value(const pairfit::Series* s,const double* u,int m,double* o){return s->eval(u,m,o);}
}

