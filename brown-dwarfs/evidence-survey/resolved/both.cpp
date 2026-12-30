// Exact change of measure from a fitted linear orbit to a physical prior.
// Rows are along-scan, radial/tangential image, relative RV and optional
// stellar RVS. All radii in mas, all times in days, all velocities in km/s.
#include <array>
#include <vector>
#include <cmath>
#include <algorithm>
namespace two {
using namespace std;
constexpr double Y=365.25, KV=149597870.7/86400., T=6.283185307179586, J=1047.35;
constexpr double bad=-1.e99, LOG2PI=1.83787706640934548356;
constexpr int L=11,N=12;
using Line=array<double,N>;
struct Orbit {
    double p,e,w,c,k,h,g;
    Orbit(double period,double ecc,double phase):p(period),e(ecc),w(T*phase),c(sqrt((1.-e)*(1.+e))),k(T/p){}
    inline void get(double t,double& x,double& y,double& dx,double& dy)const{
        double m=remainder(k*t+w,T);
        double z=m+copysign(.85*e,m),s=0.,a=0.;
        for(int j=0;j<12;++j){
            a=cos(z);s=sin(z);
            double d=(z-e*s-m)/(1.-e*a);
            if(abs(d)<5.e-15)break;
            z-=d;
        }
        double r=k/(1.-e*a);
        x=a-e;y=s*c;dx=-r*s;dy=r*c*a;
    }
};
struct Signal:Orbit {
    double E1,E2,N1,N2,Z1,Z2;
    Signal(const double* u):Orbit(u[0],u[1],u[2]){
        double a=u[3],ci=u[4],si=sqrt((1.-ci)*(1.+ci)),C=cos(u[5]),S=sin(u[5]),cw=cos(u[6]),sw=sin(u[6]);
        E1=a*(C*cw-S*ci*sw);E2=a*(-C*sw-S*ci*cw);
        N1=a*(S*cw+C*ci*sw);N2=a*(-S*sw+C*ci*cw);
        Z1=a*si*sw;Z2=a*si*cw;
    }
    inline double sky(double t,double a,double b)const{
        double x,y,dx,dy;get(t,x,y,dx,dy);return (E1*a+N1*b)*x+(E2*a+N2*b)*y;
    }
    inline double speed(double t)const{
        double x,y,dx,dy;get(t,x,y,dx,dy);return Z1*dx+Z2*dy;
    }
};
inline double lse(double a,double b){return max(a,b)+log1p(exp(-abs(a-b)));}
struct Visit{double t,e,n,y,err,pf,color,host,scale;};
struct RV{double t,y,s,g;};
struct Series{
    int ng,ni,nr;
    vector<Visit> list;
    vector<double> W;
    vector<RV> rv;
    double ldet=0.;
    Series(int g,int i,int n,const double* a,const double* w,const double* r):ng(g),ni(i),nr(n),W(w,w+size_t(i)*i){
        for(int j=0;j<g+i;++j,a+=9)list.push_back({a[0],a[1],a[2],a[3],a[4],a[5],a[6],a[7],a[8]});
        for(int j=0;j<n;++j,r+=4)rv.push_back({r[0],r[1],r[2],r[3]});
        for(int j=0;j<i;++j)ldet+=log(W[j*i+j]);
    }
    inline double velocities(const Orbit& wide,const Signal& a,bool primary,double fraction,
                             double pi,double z1,double z2,const double* q,double slope,double* out)const{
        double total[2]{},v[2]{},u[2]{},w=0.,det=0.;
        double o[2]{};
        for(const RV& r:rv){
            double x,y,dx,dy;wide.get(r.t,x,y,dx,dy);
            double s=fraction*(z1*dx+z2*dy)*KV/pi;
            double y0=r.y-(primary?a.speed(r.t)*KV/pi:0.)-r.t*slope;
            if(r.g){
                double h=1./(r.s*r.s+q[2]*q[2]);
                double pr=log(q[1])+.5*(log(h)-LOG2PI),bad0=log1p(-q[1])-log(2000.);
                for(int j=0;j<2;++j){
                    double d=y0+(j?-s:s)-q[0];
                    o[j]+=lse(bad0,pr-.5*h*d*d);
                }
            }else{
                double h=1./(r.s*r.s);w+=h;det+=.5*(log(h)-LOG2PI);
                for(int j=0;j<2;++j){
                    double d=y0+(j?-s:s);
                    u[j]+=h*d;v[j]+=h*d*d;
                }
            }
        }
        for(int j=0;j<2;++j){
            if(w>0.)total[j]=det+.5*(LOG2PI-log(w))-.5*(v[j]-u[j]*u[j]/w);
            out[j]=total[j];out[2+j]=o[j];
            total[j]+=o[j];
        }
        return lse(total[0],total[1])-log(2.);
    }
    // p: P (yr), e, phase (cycles), mass ratio, J_a, J_b, five normals,
    // RVS centre, signal fraction, scatter, two sets of seven orbit elements.
    // Additional inputs: 28 log alpha proposal width correction, 29 upper
    // B mass fraction. The sky and RV transforms never use fitted data twice.
    double eval(const double* p,int model,double* o)const{
        const double q=p[3],f=q/(1.+q);
        const bool ap=model&1,bp=model&2;
        Orbit wide(p[0]*Y,p[1],p[2]);
        Signal sa(p+14),sb(p+21);
        if(list.size()>390)return bad;
        Line X[390];
        double det=ldet-.5*(ng+ni-L)*LOG2PI;
        for(int j=0;j<ng+ni;++j){
            const Visit& r=list[j];
            bool image=j>=ng,B=r.host>.5;
            double x,y,dx,dy;wide.get(r.t,x,y,dx,dy);
            double m=r.scale*(image?1.:(r.host-f)),t=r.scale*r.t/Y;
            double v=r.y;
            if(ap&&(image||!B))v-=r.scale*(image?-1.:1.)*sa.sky(r.t,r.e,r.n);
            if(bp&&(image||B))v-=r.scale*sb.sky(r.t,r.e,r.n);
            double a=image?0.:r.e,b=image?0.:r.n;
            Line& row=X[j];
            row={a,b,a*t,b*t,B?0.:r.color,B?r.color:0.,r.pf*r.scale,r.e*m*x,r.e*m*y,r.n*m*x,r.n*m*y,v};
            if(!image){
                double sig=p[4+B],w=1./sqrt(sig*sig+r.err*r.err);det+=log(w);
                for(int l=0;l<N;++l)row[l]*=w;
            }
        }
        // Lower triangle times each column, in reverse row order.
        for(int j=ni-1;j>=0;--j){
            Line row{};
            for(int k=0;k<=j;++k){
                double a=W[j*ni+k];
                if(a==0.)continue;
                for(int l=7;l<N;++l)row[l]+=a*X[ng+k][l];
            }
            X[ng+j]=row;
        }
        double H[L][N]{};
        for(int i=0;i<ng+ni;++i){
            const auto& r=X[i];
            for(int j=(i<ng?0:7);j<L;++j)
                for(int k=j;k<N;++k)H[j][k]+=r[j]*r[k];
        }
        for(int j=0;j<L;++j){
            if(!(H[j][j]>1.e-18))return bad;
            double r=1./sqrt(H[j][j]);det+=log(r);
            for(int k=j;k<N;++k)H[j][k]*=r;
            for(int l=j+1;l<L;++l)
                for(int k=l;k<N;++k)H[l][k]-=H[j][l]*H[j][k];
        }
        double beta[L],fit=0.;
        for(int j=L-1;j>=0;--j){
            double a=H[j][L];
            for(int k=j+1;k<L;++k)a-=H[j][k]*beta[k];
            beta[j]=a/H[j][j];o[10+j]=beta[j];
        }
        for(int i=0;i<ng+ni;++i){
            const Line& r=X[i];double z=r[L];
            for(int j=0;j<L;++j)z-=r[j]*beta[j];
            fit+=z*z;
        }
        o[0]=fit;o[1]=det-.5*fit;
        if(model&4)return o[1];
        for(int j=L-1;j>=0;--j){
            double a=H[j][L]+(j>=6?p[j]:0.);
            for(int k=j+1;k<L;++k)a-=H[j][k]*beta[k];
            beta[j]=a/H[j][j];o[21+j]=beta[j];
        }
        double pi=beta[6],a=beta[7],b=beta[8],c=beta[9],d=beta[10];
        if(pi<225.||pi>280.)return bad;
        double xx=a*a+c*c,yy=b*b+d*d,xy=a*b+c*d;
        double rr=.5*(xx+yy+hypot(xx-yy,2.*xy));
        double axis=sqrt(rr),ci=(a*d-b*c)/rr;
        if(abs(ci)>=1.)return bad;
        double M=pow(axis/pi,3)/(p[0]*p[0]);
        if(M<.08||M>.225)return bad;
        double u=M/(1.+q),v=M*q/(1.+q);
        double ma=ap?p[17]/(pi*cbrt(u*pow(p[14]/Y,2)))*u*J:0.;
        double fb=bp?p[24]/(pi*cbrt(v*pow(p[21]/Y,2))):0.;
        // A non-positive limit selects only the prescribed apparent-track
        // experiment. Report both implied masses without a cutoff in it.
        if(p[29]>0.){
            if(ap&&(ma<.03||ma>13.))return bad;
            if(bp&&(fb<.001||fb>p[29]))return bad;
        }
        // z is the third row of an orthogonal pair, up to the ascending node.
        double z1=sqrt(max(0.,rr-xx)),z2=sqrt(max(0.,rr-yy));
        if(z1>z2)z2=-xy/z1;else z1=-xy/z2;
        double prior=log(3./(55.*log(.225/.08)*T*T*rr*rr*(1.-ci*ci)))+p[28];
        // secular acceleration v_t^2 / d in km/s/day at this distance
        double vt2=(beta[2]*beta[2]+beta[3]*beta[3])*pow(KV/(Y*pi),2);
        double slope=vt2*pi/(206264806.24709636*KV);
        double lrv=velocities(wide,sa,ap,f,pi,z1,z2,p+11,slope,o+32);
        o[2]=axis;o[3]=ci;o[4]=u*J;o[5]=v*J;
        o[6]=ma;o[7]=fb*v*J;o[8]=prior;o[9]=lrv;
        o[36]=slope;o[37]=z1;o[38]=z2;
        return o[1]+prior+lrv;
    }
};
}
extern "C" {
two::Series* scr_data(int a,int b,int c,const double* x,const double* w,const double* v){
    return new two::Series(a,b,c,x,w,v);
}
void scr_free(two::Series* s){delete s;}
double scr_eval(const two::Series* s,const double* u,int model,double* q){return s->eval(u,model,q);}
}
