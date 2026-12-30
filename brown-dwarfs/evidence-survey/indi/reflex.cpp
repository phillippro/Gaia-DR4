// Epsilon Indi Ba/Bb. Direct elliptical orbits, one 2D relative centroid,
// one FORS2 projection or one Gaia scan per row of the design.
#include "../resolved/both.cpp"
namespace ep {
using namespace two;
constexpr double P0=275.,R0=60.;
constexpr int B=13,D=27,M=32;
struct Observation { double t,u,v,y,s,pf,colour,body,width,scale,common,load; };
struct View{
    vector<Observation> v;
    double center[4]{},whiten[4][4]{},logvol,logwidth;
    View(int n,const double *input,const double* prop){
        for(int i=0;i<n;++i,input+=12)
            v.push_back({input[0],input[1],input[2],input[3],input[4],input[5],input[6],
                        input[7],input[8],input[9],input[10],input[11]});
        for(int i=0;i<4;++i)center[i]=*prop++;
        for(int i=0;i<4;++i)for(int j=0;j<4;++j)whiten[i][j]=*prop++;
        logvol=*prop++;logwidth=*prop++;
    }
    double importance(const double* p)const{
        double r=0.;
        for(int i=0;i<4;++i){
            double d=0.;for(int j=0;j<4;++j)d+=whiten[i][j]*(p[j]-center[j]);
            r+=d*d;
        }
        double base=-logvol-2.*LOG2PI+logwidth;
        double ratio=.56*exp(base-4.*log(1.7)-.5*r/(1.7*1.7))
                   +.24*exp(base-4.*log(5.)-.5*r/25.)
                   +.12*exp(base-4.*log(20.)-.5*r/400.)+.08;
        return -log(ratio);
    }
    inline double displacement(const Signal& s,const Observation& a)const{
        if(a.width<=0.)return s.sky(a.t,a.u,a.v);
        // Exact uniform exposure average. Delta E is unwrapped using
        // Kepler's equation. No circular sinc approximation for e > 0.
        double l,u,xx,yy,d,t;
        s.get(a.t-.5*a.width,l,u,d,t);
        s.get(a.t+.5*a.width,xx,yy,d,t);
        l+=s.e;xx+=s.e;u/=s.c;yy/=s.c;
        double ds=yy-u,dm=s.k*a.width,de=dm+s.e*ds;
        double x=((1.+s.e*s.e)*ds-1.5*s.e*de-.5*s.e*(xx*yy-l*u))/dm;
        double y=s.c*(l-xx)*(1.-.5*s.e*(xx+l))/dm;
        return (s.E1*a.u+s.N1*a.v)*x+(s.E2*a.u+s.N2*a.v)*y;
    }
    double ll(const double* p,int model,double *out)const{
        if(p[0]<log(6.)||p[0]>log(20.)||p[1]<0.||p[1]>.9||abs(p[2])>.5||
           p[3]<log(.35)||p[3]>log(1.45))return bad;
        const double P=exp(p[0]),q=exp(p[3]),f=q/(1.+q);
        double o[14];
        for(int i=0;i<14;++i)o[i]=p[B+i];
        for(int i=0;i<=7;i+=7)o[i+3]*=P0*cbrt(R0/J*pow(o[i]/Y,2));
        Signal A(o),C(o+7);
        Orbit wide(P*Y,p[1],p[2]);
        // Linear order is east, north, mu_e, mu_n, colour(a,b), parallax,
        // Thiele-Innes XY in east, XY in north. Last entry holds the data.
        double U[N][N]{},w=0.;
        int n=v.size(),m=0;
        while(m<n){
            double label=v[m].common,G[N]{},sum=1.;
            do{
                const auto& a=v[m];
                const int h=int(a.body);
                bool scan=h<2;
                Line r{};
                double var=a.s*a.s;
                if(h==4){
                    r[6]=1.;r[L]=a.y;
                }else if(h==5||h==6){
                    r[h-1]=1.;
                }else{
                    double x,y,dx,dy;
                    wide.get(a.t,x,y,dx,dy);
                    double g=a.scale*(scan?h-f:1.);
                    if(scan){
                        r[0]=a.u;r[1]=a.v;
                        r[2]=a.u*a.t/Y*a.scale;r[3]=a.v*a.t/Y*a.scale;
                        r[4+h]=a.colour;r[6]=a.pf*a.scale;
                        var+=p[4+h]*p[4+h];
                    }else if(h==2)var+=p[7]*p[7];
                    r[7]=a.u*g*x;r[8]=a.u*g*y;
                    r[9]=a.v*g*x;r[10]=a.v*g*y;
                    r[L]=a.y;
                    if((model&1)&&h!=1)r[L]-=a.scale*(scan?1.:-1.)*displacement(A,a);
                    if((model&2)&&h!=0)r[L]-=a.scale*displacement(C,a);
                }
                double a0=a.load*((h<2)?p[6]:1.);
                double iv=1./var;w-=.5*log(var);sum+=iv*a0*a0;
                for(int i=0;i<N;i++){
                    const double t=iv*r[i];G[i]+=t*a0;
                    for(int j=0;j<=i;j++)U[i][j]+=t*r[j];
                }
                ++m;
            }while(m<n&&v[m].common==label);
            if(sum>1.){
                w-=.5*log(sum);
                for(int i=0;i<N;i++){
                    double t=G[i]/sum;
                    for(int j=0;j<=i;j++)U[i][j]-=t*G[j];
                }
            }
        }
        // Cholesky whitening of the small normal system. Evaluate
        // det(L) and the residual norm at the conditional linear fit.
        for(int i=0;i<N;++i){
            for(int j=0;j<=i;++j){
                double z=U[i][j];
                for(int k=0;k<j;++k)z-=U[i][k]*U[j][k];
                if(i==j&&i<L){
                    if(!(z>0.))return bad;
                    U[i][j]=sqrt(z);w-=.5*log(z);
                }else if(i==j)U[i][j]=z;
                else U[i][j]=z/U[j][j];
            }
        }
        double b[L]{};
        for(int i=L-1;i>=0;--i){
            double z=U[L][i]+(i>=6?p[8+i-6]:0.);
            for(int j=i+1;j<L;++j)z-=U[j][i]*b[j];
            b[i]=z/U[i][i];
        }
        double chi=U[L][L],pi=b[6];
        if(!(pi>250.&&pi<300.&&chi>-.0001))return bad;
        double x=b[7],y=b[8],u=b[9],z=b[10];
        double xx=x*x+u*u,xy=x*y+u*z,yy=y*y+z*z;
        double aa=.5*(xx+yy+hypot(xx-yy,2.*xy)),axis=sqrt(aa);
        double ci=(x*z-u*y)/aa,mass=pow(axis/pi,3)/(P*P);
        if(!(abs(ci)<1.&&mass>.075&&mass<.16))return bad;
        double prior=log(3./(50.*log(.16/.075)*T*T*aa*aa*(1.-ci*ci)));
        double norm=w-.5*(n-L)*LOG2PI,ell=norm-.5*chi,weight=importance(p);
        if(out){
            const double ma=mass/(1.+q),mb=mass-ma;
            const double fa=model&1?o[3]/(pi*cbrt(ma*pow(o[0]/Y,2))):0.;
            const double fb=model&2?o[10]/(pi*cbrt(mb*pow(o[7]/Y,2))):0.;
            int i=0;
            for(double v:{chi,norm,prior,weight,ma*J,mb*J,fa*ma*J,fb*mb*J,fa,fb,axis,ci,
                          (model&1?o[3]:0.),(model&2?o[10]:0.),pi,ell,ell+prior,ell+prior+weight})
                out[i++]=v;
            for(double v:b)out[i++]=v;
            for(int j=i;j<M;++j)out[j]=0.;
        }
        return ell+prior+weight;
    }
};
}
extern "C" {
ep::View* ind_new(int n,const double *v,const double *q){return new ep::View(n,v,q);}
void ind_free(ep::View* v){delete v;}
double ind_one(const ep::View* v,const double* p,int model,double* m){return v->ll(p,model,m);}
int ind_many(const ep::View* v,int n,const double* p,int model,double* m,double* y){
    for(int i=0;i<n;++i)y[i]=v->ll(p+ep::D*i,model,m+ep::M*i);
    return 0;
}
}
