// Kinematics in AU, Julian year, solar mass. East, north, positive away.
// Absolute source coordinates are the subsystem barycenters at their own
// retarded J2017.5 epoch. Convert both into one simultaneous Jacobi state.
#pragma once
#include <cmath>
#include <array>
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <cstring>
#include <vector>
#include <limits>
namespace hier {
constexpr double T=6.2831853071795864769253,GM=T*T,YR=365.25, MAS=1296000000./T, MJ=1047.35;
constexpr double V=149597870700./(86400.*YR),C=299792458./V;
constexpr double BAD=-1.e90;
struct Vec {
    double x=0.,y=0.,z=0.;
    Vec operator+(Vec b)const{return {x+b.x,y+b.y,z+b.z};}
    Vec operator-(Vec b)const{return {x-b.x,y-b.y,z-b.z};}
    Vec operator*(double b)const{return {x*b,y*b,z*b};}
    double dot(Vec b)const{return x*b.x+y*b.y+z*b.z;}
    Vec cross(Vec b)const{return {y*b.z-z*b.y,z*b.x-x*b.z,x*b.y-y*b.x};}
    double len()const{return std::sqrt(dot(*this));}
    Vec unit()const{return *this*(1./len());}
    void write(double *p)const{p[0]=x;p[1]=y;p[2]=z;}
};
inline double sq(double x){return x*x;}
struct Rot {
    Vec e={1.,0.,0.},n={0.,1.,0.},d={0.,0.,1.};
    Vec back(Vec u)const{return e*u.x+n*u.y+d*u.z;}
    Vec to(Vec u)const{return {e.dot(u),n.dot(u),d.dot(u)};}
    void load(const double*a){e={a[0],a[1],a[2]};n={a[3],a[4],a[5]};d={a[6],a[7],a[8]};}
};
struct State {Vec r,v;};
struct Conic {
    Vec r,v;
    double mu,root,r0,alpha,rv;
    Conic()=default;
    Conic(Vec R,Vec U,double m):r(R),v(U),mu(GM*m),root(std::sqrt(mu)),r0(R.len()),
                    alpha(2./r0-v.dot(v)/mu),rv(r.dot(v)/root){}
    // Universal variables. We only need the departure from rectilinear
    // motion. Maclaurin forms of the Stumpff functions avoid cancellation.
    State curve(double t)const{
        double z,c2=0,c3=0,xx=0,xxx=0,rr=0,dt=t*root,x=dt/r0;
        if(t==0.)return {};
        for(int i=0;i<9;i++){
            z=alpha*x*x;
            if(std::abs(z)<.25){
                c2=.5-z*(1./24.-z*(1./720.-z*(1./40320.-z*(1./3628800.-z*(1./479001600.-z*(1./87178291200.-z/20922789888000.))))));
                c3=1./6.-z*(1./120.-z*(1./5040.-z*(1./362880.-z*(1./39916800.-z*(1./6227020800.-z/1307674368000.)))));
            }else if(z>0.){
                double u=std::sqrt(z);c2=(1.-std::cos(u))/z;c3=(u-std::sin(u))/(z*u);
            }else{
                double u=std::sqrt(-z);c2=(1.-std::cosh(u))/z;c3=(u-std::sinh(u))/(z*u);
            }
            xx=x*x*c2;xxx=x*x*x*c3;
            double err=rv*xx+(1.-alpha*r0)*xxx+r0*x-dt;
            rr=r0+rv*(x-alpha*xxx)+(1.-alpha*r0)*xx;
            if(std::abs(err)<2.e-14*(std::abs(dt)+1.e-14))break;
            if(i==8||!(rr>0.))return {{NAN,0.,0.},{}};
            x-=err/rr;
        }
        return {r*(-xx/r0)+v*(-xxx/root),r*((alpha*xxx-x)*root/(r0*rr))+v*(-xx/rr)};
    }
};
struct Orbit {
    double primary,second,mass,P,dtP,e,k,a,arel,omega,inc,phase,node,ci,si,light,mfrac;
    Vec X,Y;
    // P in the observer frame, M at arrival of the subsystem reference
    // event, omega of the luminous primary. Recession is positive.
    void setup(const double*p,double m,double rv,bool fromK,double beta,const Rot& basis){
        primary=m;light=beta;
        P=p[0];dtP=P/YR/(1.+rv/(C*V));e=p[1];phase=p[2];omega=p[3];ci=p[4];
        node=p[5];si=std::sqrt(std::max(0.,1.-ci*ci));
        if(fromK && p[6]>0.){
            double s=std::max(si,1.e-10);
            double f=std::pow(p[6]*std::sqrt(1.-e*e)/(T*V*s),3.)*dtP;
            // q^3/(1+q)^2 = f/m, monotone. Start above the root.
            double b=f/m;
            double q=std::cbrt(b)+2.*b+std::pow(b,2./3.);
            for(int i=0;i<8;i++){
                double h=q*q/sq(1.+q);
                double d=(q*h-b)*(1.+q)/((3.+q)*h);
                q-=d;
                if(std::abs(d)<1.e-14*q)break;
            }
            second=m*q;
        }else second=p[6]/MJ;
        mass=m+second;mfrac=second/mass;
        arel=second>0?std::cbrt(mass*dtP*dtP):0.;
        a=arel*mfrac;k=T*a*V*si/(dtP*std::sqrt(1.-e*e));
        double sw=std::sin(omega),cw=std::cos(omega),sn=std::sin(node),cn=std::cos(node);
        Vec R=basis.back({sn,cn,0.}),S=basis.back({cn*ci,-sn*ci,si});
        X=R*cw+S*sw;Y=(S*cw-R*sw)*std::sqrt(1.-e*e);
    }
    double anomaly(double t)const{
        double M=phase+T*t/dtP;
        M-=T*std::nearbyint(M/T);
        // Halley iterations with the solution bracket retained.
        double h=-T/2,l=T/2;
        double E=M+std::copysign(.85*e,M);
        for(int n=0;n<16;n++){
            double s=e*std::sin(E),d=1.-e*std::cos(E),f=E-M-s;
            if(std::abs(f)<1.6e-14)return E;
            if(f>0.)l=E;else h=E;
            double z=E-f*d/(d*d-.5*f*s);
            E=(z>=h && z<=l)?z:.5*(h+l);
        }
        return NAN;
    }
    // q is the flux fraction of the fainter component. q=0 for a
    // velocity of the primary. Both use exactly the same dynamical orbit.
    State at(double t,double q)const{
        if(second==0.)return {};
        double u=anomaly(t),sn=std::sin(u),cs=std::cos(u),rad=arel*(mfrac-q);
        return {(X*(cs-e)+Y*sn)*rad,(Y*cs-X*sn)*(rad*T/(dtP*(1.-e*cs)))};
    }
};
struct Input {
    bool cd;Orbit o[2];
    double speed[2],m,f,z,btime,lum[2],external;
    Rot rot[2];
    bool setup(const double*p,bool c,const Rot&r){
        cd=c;speed[0]=p[2];speed[1]=p[2]+p[3];z=p[4];btime=-z/C;
        rot[1]=r;
        o[0].setup(p+5,p[0],speed[0],!cd,0.,rot[0]);
        o[1].setup(p+12,p[1]/MJ,speed[1],cd,p[19],rot[1]);
        lum[0]=0.;lum[1]=p[19];external=p[28];
        m=o[0].mass+o[1].mass;f=o[1].mass/m;
        return o[0].second<.08 && o[1].second<=o[1].primary*1.000001
            && o[1].light<=o[1].mfrac+1.e-12 && external<=o[1].mfrac+1.e-12 && m>0.;
    }
};
// Diagnostic measurement controls only. For an unrecorded recoil use
// barycentric light weights in that channel. Leave masses, forces, other
// channels and the spectroscopic response unchanged.
inline double response(const Input&q,int j,int kind,int mask){
    if((mask==1&&j==0)||(mask==2&&j==1)||(mask==3&&kind==1)||(mask==4&&j==1&&kind>=2))
        return q.o[j].mfrac;
    return j==1&&kind>=2?q.external:q.lum[j];
}
struct Track {
    Vec pos,vel;double d,rate,share;
    Conic outer;
};
struct Joint {
    const Input& q;
    Track a[2];
    explicit Joint(const Input&input,const double*b):q(input){
        for(int j=0;j<2;j++){
            const double *p=b+5*j;
            auto& w=a[j];
            const auto& basis=q.rot[j];
            w.d=MAS/b[10]+j*q.z;
            w.rate=1.+q.speed[j]/(C*V);
            w.share=j?(1.-q.f):-q.f;
            Vec los=basis.back({p[0]/MAS,p[1]/MAS,1.}).unit();
            Vec tangent=basis.back({p[2],p[3],0.});
            w.pos=los*w.d;
            w.vel=(tangent-los*(tangent.dot(los)))*(w.d*w.rate/(MAS*Vec{p[0]/MAS,p[1]/MAS,1.}.len()))+los*(q.speed[j]/V);
        }
        // B at t_B=-DeltaD/c is known, A at t_A=0 is known.
        // Iterate the small accelerative correction over this light time.
        double h=q.btime;
        Vec R=a[1].pos-a[0].pos-a[1].vel*h,U=a[1].vel-a[0].vel;
        State j{};
        for(int k=0;k<3;k++){
            a[0].outer=Conic(R+(j.v*h-j.r)*(1.-q.f),U-j.v*(1.-q.f),q.m);
            j=a[0].outer.curve(h);
        }
        const auto& w=a[0].outer;
        a[1].outer=Conic(w.r+w.v*h+j.r,w.v+j.v,q.m);
    }
    // t is elapsed arrival time in Julian years. Propagate the two
    // subsystem barycenters on the very same outer conic.
    State eval(int j,double t,double light,bool full)const{
        const auto&w=a[j];
        double dt=t/w.rate;
        State y;
        for(int k=0;k<3;k++){
            State g=w.outer.curve(dt),o=q.o[j].at(dt,light);
            y={w.pos+w.vel*dt+g.r*w.share+o.r,w.vel+g.v*w.share+o.v};
            if(!full)break;
            double delay=dt-t+(y.r.len()-w.d)/C;
            if(std::abs(delay)<3.e-13)break;
            dt-=delay/w.rate;
        }
        return y;
    }
    double rv(int j,double t,bool full)const{
        State u=eval(j,t,0.,full);
        return V*u.v.dot(u.r)/u.r.len();
    }
    // Fitted wide orbit and prior. Soft edges are used in the pilot
    // density only, and the exact bound conditions enter the final ratio.
    double prior(bool full,double*out)const{
        const auto&r=a[0].outer;
        double h=r.r.cross(r.v).len();
        double e=std::sqrt(std::max(0.,1.-r.alpha*h*h/r.mu));
        double per=h*h/(r.mu*(1.+e)),maxa=q.cd?3000.:50000.;
        double minr=std::max(q.cd?5.:10.,5.*std::max(q.o[0].arel*(1.+q.o[0].e),q.o[1].arel*(1.+q.o[1].e)));
        double radius=q.cd?66.:1554.,mr=q.cd?.44:.82;
        if(out){
            out[0]=1./r.alpha;out[1]=e;out[2]=per;out[3]=r.r0;out[4]=r.v.len()*V;
            out[5]=std::sqrt(2.*r.mu/r.r0)*V;out[6]=minr;
            out[7]=MAS/a[1].d;out[8]=q.z;out[9]=q.speed[1]-q.speed[0];
            r.r.write(out+10);r.v.write(out+13);
            (a[0].pos+r.r*q.f).write(out+16);
            (a[0].vel+r.v*q.f).write(out+19);
            for(int j=0;j<2;j++){
                auto& o=q.o[j];double* z=out+22+6*j;
                z[0]=o.second*MJ;z[1]=o.arel;z[2]=o.a;z[3]=o.k;
                z[4]=o.arel*(o.mfrac-o.light)*MAS/a[j].d;z[5]=o.mfrac;
            }
            out[34]=q.m;out[35]=q.f;
            out[36]=std::acos(std::clamp(-r.r.cross(r.v).z/h,-1.,1.))*360./T;
            double d=MAS/r.r0;
            out[37]=d*r.mu/(r.r0*r.r0);
            out[38]=MAS/a[0].d*r.mu*std::hypot(r.r.x,r.r.y)/(r.r0*r.r0*r.r0);
            out[39]=std::sqrt(std::abs(1./(r.alpha*r.alpha*r.alpha*q.m)));
        }
        if(full && (r.alpha<=1./maxa||per<minr))return BAD;
        double x=radius*r.alpha,lo=radius/maxa;
        double w=1.5*std::log(std::max(x,lo)*mr/q.m);
        // Explicit observational-coordinate prior includes the leading
        // volume factor for the B position and transverse velocity.
        w+=4.*std::log(a[1].d*(q.cd?44.65:28.19565)/MAS)+2.*std::log(a[1].rate);
        if(!full){
            w-=.5*sq(std::min(0.,(x-lo)/.18));
            w-=.5*sq(std::min(0.,(per-minr)/(q.cd?2.0:5.0)));
        }
        return w;
    }
};
} // namespace
