// Velocity geometry for an importance distribution. The retained model
// probability is evaluated by the independent full likelihood afterwards.
#include "stellar.cpp"
extern "C" void star_rv(const pairs::Joint* s,int n,const double* p,const double* b,
                         int step,const double* orbit,double* out) {
    using namespace two;
    // b columns are fitted parallax, the four Thiele-Innes constants,
    // and the odds of the first reflected wide-orbit solution.
    for(int j=0;j<n;++j,p+=step*(60+s->nc),b+=step*6,orbit+=3,out+=5) {
        const bool close=s->layout==11;
        double H[5][5]={},off[10][6]={};
        double inv=1.;
        Orbit small(orbit[0],orbit[1],orbit[2]),outer(p[0]*Y,p[1],p[2]);
        double Z=0.,W=0.;
        if(close){
            double a=b[1]*b[1]+b[3]*b[3],u=b[2]*b[2]+b[4]*b[4],v=b[1]*b[2]+b[3]*b[4];
            double big=.5*(a+u+hypot(a-u,2.*v));
            Z=sqrt(max(0.,big-a));W=copysign(sqrt(max(0.,big-u)),-v);
            if(abs(W)>Z&&W!=0.)Z=-v/W;else if(Z>0.)W=-v/Z;
            inv=(b[5]>.5?1.:-1.)*KV*1000.*p[3]/((1.+p[3])*b[0]);
        }
        for(auto &r:s->rv){
            int g=r.group;
            double dt=r.t/Y-p[10];
            double w=1.e-6/(r.s*r.s+p[49+g]*p[49+g]);
            double z[5]={1000.*r.y,0.,0.,1000.*p[11]*dt,500.*p[12]*dt*dt};
            double x,y,v,u;
            if(close){
                outer.get(r.t,x,y,v,u);
                z[0]+=inv*(Z*v+W*u);
            }
            small.get(r.t,x,y,v,u);
            z[1]=v*small.c/small.k; z[2]=u*small.c/small.k;
            off[g][5]+=w;
            for(int k=0;k<5;++k){
                off[g][k]+=w*z[k];
                for(int l=k;l<5;++l)H[k][l]+=w*z[k]*z[l];
            }
        }
        for(int g=0;g<s->nzero;++g){
            for(int k=0;k<5;++k)for(int l=k;l<5;++l)H[k][l]-=off[g][k]*off[g][l]/off[g][5];
        }
        H[3][3]+=1.;H[4][4]+=1.;
        for(int d=4;d>=3;--d){
            for(int k=0;k<d;++k)for(int l=k;l<d;++l)H[k][l]-=H[k][d]*H[l][d]/H[d][d];
        }
        out[0]=H[1][1]; out[1]=H[1][2];out[2]=H[2][2];
        out[3]=H[0][1];out[4]=H[0][2];
    }
}
