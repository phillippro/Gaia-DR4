// Share the Keplerian and RV implementation with the two-target study.
#include "../binary.cpp"
#include "lens/finite.hpp"

// Keep parallax explicit, integrate position and proper motion, sum both orbit poles.
double fixed_plx(Orbit &o, const double *a,int n,double plx,double *retro) {
    double M[2][6][6]={}, cn=cos(o.node), sn=sin(o.node), ll=0;
    for(int i=0;i<n;++i,a+=7) {
        double u,v;o.uv(a[0],u,v);
        double s=a[1], cs=a[2], dt=a[3], w=1./(sq(a[6])+sq(o.ja));
        ll+=.5*log(w);
        double aph=(o.a1-o.light*o.a)*plx;
        double dx=aph*u*(s*sn+cs*cn), dy=aph*v*o.ci*(s*cn-cs*sn);
        for(int pole=0;pole<2;pole++){
            double x[6]={s,cs,s*dt,cs*dt,0.,a[5]-a[4]*plx-dx+(pole?dy:-dy)};
            for(int j=0;j<6;j++)
                for(int k=j;k<6;k++) M[pole][j][k]+=x[j]*w*x[k];
        }
    }
    double temp[5]; M[0][4][4]=M[1][4][4]=1.;
    double l=linear(M[0],temp), r=linear(M[1],temp);
    *retro=exp(r-add(l,r)); return ll+add(l,r)-log(2.);
}

// Physical templates integrate the two resolved images over the photosphere.
// Each event has independently projected local offset and slope in W.
static void joint_curve(Orbit &o,const double *p,double *out,const double *pars,int fine){
    const double re=sqrt(8.490e-6*o.m*o.q*o.z[0]*au/rs)/o.r, rr=o.r2/o.r;
    double v=pars[14], front=(1-pars[15])*pars[17]*1e6;
    finite4::Lens lens(re,rr,o.ld,v);
    out[15]=front*finite4::pulse(o.b[0],re,rr,o.ld,v);
    out[25]=re;
    out[26]=front*finite4::pulse(o.b[0],re,0.,o.ld,v);
    double d[2]={},h[2]={};
    while(p[0]>0){
        int n=int(p[0]),j=int(p[1]);double t=o.tc[j]+p[2]*o.P-p[3],dil=p[4];
        const double *x=p+5,*w=x+n,*Y=w+n,*W=Y+n;
        p+=5+3*n+n*n;
        double b=o.b[j],tau=o.tau[j],y[512];
        double hw=tau*sqrt(max(0.,sq(j?1+rr:1.5)-sq(b)));
        int l=lower_bound(x,x+n,t-hw-.012)-x,r=upper_bound(x+l,x+n,t+hw+.012)-x;
        for(int i=l;i<r;i++){
            double a=x[i]-t, dd=sqrt(sq(b)+sq(a/tau));
            double f=0;
            if(j && sqrt(sq(b)+sq((abs(a)+.5*w[i])/tau))<1-rr) f=-1;
            else if(!j || abs(a)-w[i]*.5<=hw) {
                int num=fine?fine:((j||abs(dd-1)<.08+.5*w[i]/tau)?9:2);
                for(int k=0;k<num;++k) {
                    double ds=sqrt(sq(b)+sq((a+w[i]*((k+.5)/num-.5))/tau));
                    f+=j?-finite4::eclipse(ds,rr):front*lens(ds);
                }
                f/=num;
            }
            y[i]=f*dil; d[j]+=Y[i]*y[i];
        }
        for(int i=l;i<r;i++){
            const double *row=W+n*i;double z=0;
            for(int k=l;k<r;k++) z+=row[k]*y[k];
            h[j]+=z*y[i];
        }
    }
    out[21]=d[0];out[22]=h[0];out[23]=d[1];out[24]=h[1];
}
extern "C" void forward(int n,int fine,const double *params,int na,const double *ast,int nv,const double *rv,const double *tess,double *out){
    for(int i=0;i<n;i++,params+=18,out+=27){
        Orbit o(params,true,false);
        out[0]=fixed_plx(o,ast,na,params[16],out+1);out[2]=params[16];
        out[3]=velocities(o,rv,nv,out+4);
        out[7]=o.q*o.m;out[8]=o.a;out[9]=o.tc[0];out[10]=o.tc[1];
        out[11]=o.b[0];out[12]=o.b[1];out[13]=o.tau[0];out[14]=o.tau[1];
        out[16]=o.tp;out[17]=o.r2;out[18]=o.z[0];out[19]=o.a1;out[20]=o.e;
        if(o.b[0]>=1. || o.b[1]>=1.){out[0]=-1.e90;continue;}
        joint_curve(o,tess,out,params,fine);
    }
}
