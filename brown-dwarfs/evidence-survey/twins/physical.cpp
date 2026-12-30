// A direct evaluation in physical coordinates. No linear posterior map,
// angular proposal, or conditional prior boundaries in this calculation.
// The state specifies barycentre and wide apparent elements explicitly.
// Input period, phase and amplitude are physical, the amplitude argument
// being *mass fraction* rather than angle. Output log densities include
// all normalization terms for comparing physical states of the same data.
#include "coupled.cpp"
namespace temper {
using namespace lu;
constexpr int width=19;
inline void state(const Joint& s,const double* p,int parent,int add,double* out){
    fill(out,out+width,0.);
    out[0]=bad;
    const double* b=p+6;
    double pi=b[6];
    if(pi<475. || pi>525.)return;
    double xx=b[7]*b[7]+b[9]*b[9],yy=b[8]*b[8]+b[10]*b[10],xy=b[7]*b[8]+b[9]*b[10];
    double rr=.5*(xx+yy+hypot(xx-yy,2.*xy)),axis=sqrt(rr),ci=(b[7]*b[10]-b[8]*b[9])/rr;
    double M=pow(axis/pi,3)/(p[0]*p[0]);
    if(abs(ci)>=1. || M<.035 || M>.10)return;
    double q=p[3],u=M/(1.+q),v=M-u,f=q/(1.+q);
    double z1=sqrt(max(0.,rr-xx)),z2=sqrt(max(0.,rr-yy));
    if(z1>z2)z2=-xy/z1;else z1=-xy/z2;
    double prior=log(3./(50.*log(.10/.035)*T*T*rr*rr*(1.-ci*ci)));
    Orbit wide(p[0]*Y,p[1],p[2]);
    double a[14];
    for(int i=0;i<14;++i)a[i]=p[17+i];
    for(int j=0;j<2;++j)a[7*j+3]*=pi*cbrt((j?v:u)*pow(a[7*j]/Y,2));
    Signal sa(a),sb(a+7);
    // log densities per channel at both endpoints. Identical coordinates.
    double A[2]{},B[2]{},I[2]{},R[2]{},sky[2][400],temp[2][400],var[400];
    int full=parent|add;
    for(int i=0;i<s.ng+s.ni;++i){
        const auto& r=s.list[i];
        double t=r.t/Y,x,y,dx,dy;wide.get(r.t,x,y,dx,dy);
        bool im=i>=s.ng,h=r.host>.5;
        double oe=b[7]*x+b[8]*y,on=b[9]*x+b[10]*y;
        double mu=(r.e*oe+r.n*on)*r.scale*(im?1.:r.host-f);
        if(!im){
            mu+=r.e*(b[0]+b[2]*r.scale*t)+r.n*(b[1]+b[3]*r.scale*t)
                +r.color*b[4+int(h)]+r.pf*pi*r.scale;
            double j=p[4+int(h)];var[i]=r.err*r.err+j*j;
        }
        double da=(full&1)&&(im||!h)?r.scale*(im?-1.:1.)*sa.sky(r.t,r.e,r.n):0.;
        double db=(full&2)&&(im|| h)?r.scale*sb.sky(r.t,r.e,r.n):0.;
        double z=r.y-mu-((parent&1)?da:0.)-((parent&2)?db:0.);
        for(int k=0;k<2;++k){
            double w=z-(k?((add&1)?da:db):0.);
            if(im)sky[k][i-s.ng]=w;else temp[k][i]=w;
        }
    }
    for(int i=0;i<s.ng;++i){
        int j=int(s.extra[i*2+1])-1;
        if(j>=0&&j<i)continue;
        for(int k=0;k<2;++k){
            double w=temp[k][i];
            if(j>=0){
                double z=temp[k][j],det=var[i]*var[j]-.04*.04;
                double d=(w*w*var[j]-2.*w*z*.04+z*z*var[i])/det;
                // All simultaneous bivariate terms are kept together in B.
                B[k]-=LOG2PI+.5*log(det)+3.*log1p(.25*d);
            }else{
                double sc=log(.375)-.5*log(var[i])-2.5*log1p(.25*w*w/var[i]);
                (s.list[i].host>.5?B[k]:A[k])+=sc;
            }
        }
    }
    for(int k=0;k<2;++k){
        I[k]=s.ldet-.5*s.ni*LOG2PI;
        for(int i=0;i<s.ni;++i){
            double w=0.;
            for(int j=0;j<=i;++j)w+=s.W[i*s.ni+j]*sky[k][j];
            I[k]-=.5*w*w;
        }
        double aux[4]{};int code=k?full:parent;
        R[k]=s.velocities(wide,sa,sb,code&1,code&2,pi,z1,z2,aux);
    }
    out[0]=prior+A[0]+B[0]+I[0]+R[0];
    out[1]=(A[1]-A[0])+(B[1]-B[0])+(I[1]-I[0])+(R[1]-R[0]);
    out[2]=A[0]+B[0];out[3]=A[1]+B[1];out[4]=I[0];out[5]=I[1];
    out[6]=R[0];out[7]=R[1];out[8]=prior;out[9]=u*J;out[10]=v*J;
    out[11]=a[3];out[12]=a[10];out[13]=axis;out[14]=pi;
    int h=add==2;
    out[15]=p[20+7*h]*out[9+h];
    out[16]=a[7*h+3]*KV*T/pi/a[7*h]*sqrt((1.-pow(a[7*h+4],2))/(1.-pow(a[7*h+1],2)));
    out[17]=z1;out[18]=z2;
}
}
extern "C" int lu_batch(const lu::Joint* s,int parent,int add,int n,const double* x,double* y){
    if(s->ng>=400||s->ni>=400||parent&add||(add!=1&&add!=2))return 1;
    for(int j=0;j<n;++j)temper::state(*s,x+31*j,parent,add,y+temper::width*j);
    return 0;
}

