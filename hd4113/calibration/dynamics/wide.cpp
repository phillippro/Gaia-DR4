// Sensitivity to B, treating the A+b,C,B hierarchy to pairwise quadrupole
// order for C-B. Retain the fourth-order b-C Hamiltonian and inner GR.
// At quadrupole order the magnitude of the outermost angular momentum is
// constant, so only its direction, N, enters the dynamics.
#define FOURTH
#include "secular.cpp"

namespace {
struct Triple {
    State s;
    Vec N;
    Triple operator+(Triple b)const{return {s+b.s,N+b.N};}
    Triple operator*(double f)const{return {s*f,N*f};}
    double norm2()const{return s.norm2()+N.norm2();}
};
struct External {
    System inner;
    double rate,ratio;
    Triple rhs(Triple z,double *H=nullptr)const{
        State d=inner.rhs(z.s,H);
        Vec n=z.N,k=z.s.k,f=z.s.f;
        double x=f.dot(n),y=k.dot(n);
        if(H)*H+=rate/inner.eta*(1-6*f.norm2()-3*y*y+15*x*x)/8.;
        Vec dk=n*(-.75*rate*y);
        Vec df=(n*(3.75*x)-f*1.5)*rate;
        Vec torque=dk.cross(k)+df.cross(f);
        d.k=d.k+torque;
        d.f=d.f+dk.cross(f)+df.cross(k);
        return {d,torque*(-ratio)};
    }
    Vec total(Triple z)const{return z.N+z.s.total(inner.eta)*ratio;}
};
// Independent Cash-Karp embedded 5(4) pair.
double advance(const External& sys,Triple y,Triple a,double h,Triple& v){
    Triple b=sys.rhs(y+a*(h/5));
    Triple c=sys.rhs(y+(a*(3./40)+b*(9./40))*h);
    Triple d=sys.rhs(y+(a*.3+b*(-.9)+c*1.2)*h);
    Triple e=sys.rhs(y+(a*(-11./54)+b*2.5+c*(-70./27)+d*(35./27))*h);
    Triple f=sys.rhs(y+(a*(1631./55296)+b*(175./512)+c*(575./13824)+
                       d*(44275./110592)+e*(253./4096))*h);
    v=y+(a*(37./378)+c*(250./621)+d*(125./594)+f*(512./1771))*h;
    Triple error=(a*(37./378-2825./27648)+c*(250./621-18575./48384)+
                  d*(125./594-13525./55296)+e*(-277./14336)+f*(512./1771-1./4))*h;
    return std::sqrt(error.norm2());
}
int run_wide(const double *p,double years,double tol,double *out){
    const External sys{{p[12],p[13],p[14],p[17]},p[21],p[22]};
    Triple z{read_state(p),vec(p+18)};
    Vec L=sys.total(z);
    double H;
    Triple dz=sys.rhs(z,&H);
    const double scale=p[15],end=years/scale,ecut=1.-.03/p[16],outercut=1.-8*p[16]/p[23];
    if(outercut<=z.s.f.norm() || end<=0 || tol<=0)return 1;
    double t=0,dt=.002,emin=z.s.e.norm(),emax=emin,clo=z.s.f.norm(),chi=clo;
    double threshold=-1,errH=0,errL=0,errC=0;
    int stop=0,steps=0;
    while(t<end){
        if(++steps>1000000 || dt<1e-14 || !std::isfinite(dt))return 2;
        dt=min(dt,end-t);
        Triple v;
        double err=advance(sys,z,dz,-dt,v);
        if(!std::isfinite(err))return 3;
        double fac=err>0?std::clamp(.88*std::pow(tol/err,.2),.2,4.):4.;
        if(err>tol){dt*=fac;continue;}
        double Hv;
        Triple dv=sys.rhs(v,&Hv);
        double a=dz.s.e.dot(z.s.e),b=dv.s.e.dot(v.s.e);
        double e=v.s.e.norm(),ex=e;
        if(a*b<0)ex=interp(z.s,v.s,dz.s,dv.s,-dt,a/(a-b)).e.norm();
        emin=min(emin,min(e,ex));emax=max(emax,max(e,ex));
        if(emin<.1 && threshold<0)threshold=(t+dt)*scale;
        double outer=v.s.f.norm();
        clo=min(clo,outer);chi=max(chi,outer);
        errH=max(errH,std::abs(Hv-H));
        errL=max(errL,(sys.total(v)-L).norm());
        errC=max({errC,v.s.constraint(),std::abs(v.N.norm2()-1)});
        z=v; dz=dv; t+=dt;
        // Stop at first sampled violation. The time is only accurate to one step.
        if(emax>=ecut || outer>=outercut){
            stop=emax>=ecut?1:2;
            break;
        }
        dt=min(dt*fac,.03);
    }
    int i=0;
    for(double x:{t*scale,emin,emax,clo,chi,threshold,double(stop),errH,errL,errC})out[i++]=x;
    return 0;
}
}
extern "C" int wide(int n,const double *p,double years,double tol,double *out){
    for(int i=0;i<n;i++){
        int rc=run_wide(p+24*i,years,tol,out+10*i);
        if(rc)return rc;
    }
    return 0;
}
