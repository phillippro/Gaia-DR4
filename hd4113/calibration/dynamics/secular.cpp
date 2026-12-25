// Double-averaged finite-mass Jacobi Hamiltonian. Liu, Munoz & Lai (2015),
// eqs. 7-10 and 32. j and k are dimensionless angular momenta, e and f
// eccentricity vectors. Time unit L1/(mu1 * G*m2*a1^2/a2^3).
#include <cmath>
#include <algorithm>
#include <limits>
using std::max;
using std::min;

struct Vec {
    double x,y,z;
    Vec operator+(Vec b)const{return {x+b.x,y+b.y,z+b.z};}
    Vec operator-(Vec b)const{return {x-b.x,y-b.y,z-b.z};}
    Vec operator*(double a)const{return {x*a,y*a,z*a};}
    double dot(Vec b)const{return x*b.x+y*b.y+z*b.z;}
    Vec cross(Vec b)const{return {y*b.z-z*b.y,z*b.x-x*b.z,x*b.y-y*b.x};}
    double norm2()const{return dot(*this);}
    double norm()const{return std::sqrt(norm2());}
};
struct State {
    Vec j,e,k,f;
    State operator+(State b)const{return {j+b.j,e+b.e,k+b.k,f+b.f};}
    State operator*(double s)const{return {j*s,e*s,k*s,f*s};}
    double norm2()const{return j.norm2()+e.norm2()+k.norm2()+f.norm2();}
    double constraint()const{
        return max({std::abs(j.norm2()+e.norm2()-1), std::abs(k.norm2()+f.norm2()-1),
                    std::abs(j.dot(e)), std::abs(k.dot(f))});
    }
    Vec total(double eta)const{return k+j*eta;}
    void write(double *out)const{
        int a=0;
        for(auto v:{j,e,k,f}){out[a++]=v.x;out[a++]=v.y;out[a++]=v.z;}
    }
};
Vec vec(const double *p){return {p[0],p[1],p[2]};}
State read_state(const double *p){return {vec(p),vec(p+3),vec(p+6),vec(p+9)};}

#ifdef FOURTH
#include "fourth.hpp"
#endif
struct System {
    double oct, gr, eta;
#ifdef FOURTH
    double hex;
#ifdef BULGES
    double tide, rotation;
#endif
#endif
    // Keep |k| dependence in BOTH multipoles and propagate outer orbit.
    State rhs(State u, double *energy=nullptr, State *gradient=nullptr)const{
        auto [j,e,k,f]=u;
        double s=1./k.norm(), r=1./j.norm();
        Vec n=k*s;
        double x=e.dot(n), y=j.dot(n), z=e.dot(f), w=j.dot(f);
        double q=s*s*s/8., o=15./64.*oct*s*s*s*s*s;
        double b=8*e.norm2()-1-35*x*x+5*y*y;
        double Hq=q*(1-6*e.norm2()-3*y*y+15*x*x);
        double Ho=o*(z*b+10*x*w*y);
        if(energy)*energy=Hq+Ho-gr*r;
        double hx=30*q*x+o*(-70*x*z+10*w*y);
        double hy=-6*q*y+o*(10*y*z+10*x*w);
        Vec gj=n*hy+f*(10*o*x*y)+j*(gr*r*r*r);
        Vec ge=n*hx+f*(o*b)+e*(16*o*z-12*q);
        Vec gn=e*hx+j*hy;
        Vec gk=(gn-n*(gn.dot(n)+3*Hq+5*Ho))*s;
        Vec gf=e*(o*b)+j*(10*o*x*y);
#ifdef FOURTH
        Dual he=fourth(e.norm2(),f.norm2(),x,y,z,w,hex*s*s*s*s*s*s*s);
        Vec hn=e*he.g[2]+j*he.g[3];
        if(energy)*energy+=he.v;
        gj=gj+n*he.g[3]+f*he.g[5];
        ge=ge+e*(2*he.g[0])+n*he.g[2]+f*he.g[4];
        gk=gk+(hn-n*(hn.dot(n)+7*he.v))*s;
        gf=gf+f*(2*he.g[1])+e*he.g[4]+j*he.g[5];
#endif
#ifdef BULGES
        // Conservative bulges on b only. The two strengths are divided by
        // |k_initial|^3 for this normalization (Liu et al. 2015, eqs 34-44).
        // Write e^2=1-j^2 so the added Hamiltonian depends only on j.
        double e2=1.-j.norm2(),r3=r*r*r,r9=r3*r3*r3;
        if(energy)*energy-=tide*(1.+3.*e2+.375*e2*e2)*r9/15.+rotation*r3/3.;
        gj=gj+j*((tide*(1.+1.5*e2+.125*e2*e2)*r9+rotation*r3)*r*r);
#endif
        if(gradient)*gradient={gj,ge,gk,gf};
        return {gj.cross(j)+ge.cross(e),gj.cross(e)+ge.cross(j),
                (gk.cross(k)+gf.cross(f))*eta,(gk.cross(f)+gf.cross(k))*eta};
    }
};
// Dormand-Prince 5(4) pair with first-same-as-last derivative reuse.
struct Step {State y,dy; double error;};
Step trial(const System &sys, State u, State k1, double h){
    State k2=sys.rhs(u+k1*(h/5));
    State k3=sys.rhs(u+(k1*(3./40)+k2*(9./40))*h);
    State k4=sys.rhs(u+(k1*(44./45)+k2*(-56./15)+k3*(32./9))*h);
    State k5=sys.rhs(u+(k1*(19372./6561)+k2*(-25360./2187)+k3*(64448./6561)+k4*(-212./729))*h);
    State k6=sys.rhs(u+(k1*(9017./3168)+k2*(-355./33)+k3*(46732./5247)+k4*(49./176)+k5*(-5103./18656))*h);
    State y=u+(k1*(35./384)+k3*(500./1113)+k4*(125./192)+k5*(-2187./6784)+k6*(11./84))*h;
    State k7=sys.rhs(y);
    State err=(k1*(71./57600)+k3*(-71./16695)+k4*(71./1920)+k5*(-17253./339200)+k6*(22./525)+k7*(-1./40))*h;
    return {y,k7,std::sqrt(err.norm2())};
}
// Interpolate turning points by a cubic Hermite segment in the vectors.
State interp(State a,State b,State da,State db,double h,double w){
    double v=1-w;
    return a*(v*v*(1+2*w))+b*(w*w*(1+2*v))+da*(h*v*v*w)+db*(-h*w*w*v);
}
extern "C" double field(const double *p, double *dy, double *gradient){
#ifdef BULGES
    System sys{p[12],p[13],p[14],p[17],p[18],p[19]};
#elif defined(FOURTH)
    System sys{p[12],p[13],p[14],p[17]};
#else
    System sys{p[12],p[13],p[14]};
#endif
    double H;
    State grad;
    sys.rhs(read_state(p),&H,&grad).write(dy);
    grad.write(gradient);
    return H;
}

// Integrate up to the requested lookback time or the first close passage.
// Record threshold crossings in integration order, not as a survival estimate.
int evolve(const double *p, double years,double qstop,double tol,double *out,
           int nsample,double *track){
    State u=read_state(p);
#ifdef BULGES
    System sys{p[12],p[13],p[14],p[17],p[18],p[19]};
#elif defined(FOURTH)
    System sys{p[12],p[13],p[14],p[17]};
#else
    System sys{p[12],p[13],p[14]};
#endif
    double unit=p[15], a=p[16], sign=years>0?1.:-1.;
    double end=std::abs(years)/unit;
    double e0=u.e.norm(), limit=1-qstop/a;
    if(!(e0>=0 && e0<limit && limit<1 && tol>0 && end>0 && u.constraint()<1e-8))return 1;
    double H0;
    State du=sys.rhs(u,&H0);
    Vec total=u.total(sys.eta);
    double t=0,dt=min(end,0.003),emin=e0,emax=e0,tmin=0,tmax=0;
    double low[]={.05,.10,.20,.30,.50};
    double first[]={-1,-1,-1,-1,-1};
    double firsthigh=-1, firstpeak=-1, prevpeak=-1, peakgap=0, eprev=e0;
    int npeaks=0,steps=0,tries=0;
    double maxH=0,maxc=0,maxL=0,duty=0,firstq05=-1;
    int samp=0;
    if(nsample>1)u.write(track+12*samp++);
    while(t<end){
        if(++tries>2000000 || !std::isfinite(dt) || dt<1.e-14)return 2;
        dt=min(dt,end-t);
        double h=dt*sign;
        Step step=trial(sys,u,du,h);
        if(!std::isfinite(step.error))return 3;
        double factor=step.error>0 ? std::clamp(.9*std::pow(tol/step.error,.2),.2,4.) : 4.;
        if(step.error>tol){dt*=factor;continue;}
        steps++;
        State v=step.y, dv=step.dy;
        double e=v.e.norm();
        double d0=du.e.dot(u.e)*sign,d1=dv.e.dot(v.e)*sign;
        double extrem=e, w=1;
        bool turn=d0*d1<0;
        if(turn) {
            w=d0/(d0-d1);
            State z=interp(u,v,du,dv,h,w);
            double dmid=sys.rhs(z).e.dot(z.e)*sign;
            w=std::clamp(w-dmid/(d1-d0),0.,1.);
            extrem=interp(u,v,du,dv,h,w).e.norm();
        }
        double stopfrac=1;
        if(max(e,extrem)>=limit){
            double lo=0,hi=extrem>=limit?w:1.;
            for(int i=0;i<30;i++){
                double m=.5*(lo+hi);
                if(trial(sys,u,du,h*m).y.e.norm()>=limit)hi=m;else lo=m;
            }
            stopfrac=hi;
        }
        auto observe=[&](double e1,double e2,double f1,double f2){
            if(f2<=f1)return;
            auto crossing=[&](double level){
                return f1+(f2-f1)*(level-e1)/(e2-e1);
            };
            for(int i=0;i<5;i++)if(first[i]<0 && e1>=low[i] && e2<low[i])
                first[i]=(t+dt*crossing(low[i]))*unit;
            if(firsthigh<0 && e1<.9 && e2>=.9)firsthigh=(t+dt*crossing(.9))*unit;
            if(firstq05<0 && e1<1-.05/a && e2>=1-.05/a)firstq05=(t+dt*crossing(1-.05/a))*unit;
            if(e1>=.9 && e2>=.9)duty+=dt*(f2-f1);
            else if(e1>=.9)duty+=dt*(crossing(.9)-f1);
            else if(e2>=.9)duty+=dt*(f2-crossing(.9));
            if(e2<emin){emin=e2;tmin=t+dt*f2;}
            if(e2>emax){emax=e2;tmax=t+dt*f2;}
        };
        if(turn && w<stopfrac){
            observe(eprev,extrem,0,w);
            if(d0>0){
                if(npeaks==0)firstpeak=(t+w*dt)*unit;
                else peakgap+=t+w*dt-prevpeak;
                npeaks++;prevpeak=t+w*dt;
            }
            observe(extrem,stopfrac<1?limit:e,w,stopfrac);
        }else observe(eprev,stopfrac<1?limit:e,0,stopfrac);
        // Interpolate interior samples only. Computing the endpoint as
        // end*(nsample-1)/(nsample-1) can round above the integration limit.
        while(nsample>1 && samp<nsample-1 && end*samp/(nsample-1)<=t+dt*stopfrac){
            double f=(end*samp/(nsample-1)-t)/dt;
            interp(u,v,du,dv,h,f).write(track+12*samp++);
        }
        if(stopfrac<1){
            Step final=trial(sys,u,du,h*stopfrac);
            v=final.y;dv=final.dy;
        }
        t+=dt*stopfrac;
        u=v;du=dv;eprev=e;
        if(steps%24==0 || t>=end || stopfrac<1){
            double H;
            sys.rhs(u,&H);
            maxH=max(maxH,std::abs(H-H0));
            maxc=max(maxc,u.constraint());
            maxL=max(maxL,(u.total(sys.eta)-total).norm());
        }
        if(stopfrac<1)break;
        dt=min(.05,dt*factor);
    }
    if(nsample>1 && t>=end && samp==nsample-1)u.write(track+12*samp++);
    int k=0;
    for(double r:{t*unit,emin,emax,tmin*unit,tmax*unit,first[0],first[1],first[2],first[3],first[4],
            firsthigh,firstq05,firstpeak,double(npeaks),npeaks>1?peakgap*unit/(npeaks-1):-1.,
            duty/t,maxH,maxc,maxL,double(steps),double(tries),double(samp)})out[k++]=r;
    u.write(out+k);
    return 0;
}
extern "C" int batch(int count,const double *p,double years,double qstop,double tol,double *out,
                     int nsample,double *tracks){
#ifdef BULGES
    constexpr int columns=20;
#elif defined(FOURTH)
    constexpr int columns=18;
#else
    constexpr int columns=17;
#endif
    for(int i=0;i<count;i++){
        int rc=evolve(p+columns*i,years,qstop,tol,out+34*i,nsample,tracks?tracks+12*nsample*i:nullptr);
        if(rc)return rc;
    }
    return 0;
}
