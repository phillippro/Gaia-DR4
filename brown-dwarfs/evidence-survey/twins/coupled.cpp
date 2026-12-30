// Conditional linear marginalization shared with SCR J1845. Two BD primaries.
// The absolute Gaia time series share one barycenter. Differential velocities
// are A minus B. Input lines for positions are B minus A.
#include "../resolved/both.cpp"
namespace lu {
using namespace two;
struct Night{
    double t, y, s;
    vector<double> times;
};
struct Joint {
    int ng,ni,nr;
    vector<Visit> list;
    vector<double> W;
    vector<Night> rv;
    vector<double> extra;
    double ldet=0.;
    Joint(int g,int i,int n,int cols,const double* a,const double* w,const double* r,const double* ex):ng(g),ni(i),nr(n),W(w,w+size_t(i)*i),extra(ex,ex+2*g){
        for(int j=0;j<g+i;++j,a+=9)list.push_back({a[0],a[1],a[2],a[3],a[4],a[5],a[6],a[7],a[8]});
        for(int j=0;j<n;++j,r+=cols)rv.push_back({r[1],r[2],r[3],vector<double>(r+5,r+5+int(r[4]))});
        for(int j=0;j<i;++j)ldet+=log(W[j*i+j]);
    }
    inline double velocities(const Orbit& wide,const Signal& sa,const Signal& sb,bool ap,bool bp,
                             double pi,double z1,double z2,double* out)const{
        if(rv.empty()){for(int i=0;i<4;++i)out[i]=0.;return 0.;}
        double total[2]{},v[2]{},u[2]{},w=0.,det=0.;
        for(const auto& r:rv){
            double x,y,dx,dy;wide.get(r.t,x,y,dx,dy);
            double s=(z1*dx+z2*dy)*KV/pi;
            double delta=0.;
            if(ap || bp){
                for(double t:r.times){
                    if(ap)delta+=sa.speed(t);
                    if(bp)delta-=sb.speed(t);
                }
                delta*=KV/(pi*r.times.size());
            }
            double h=1./(r.s*r.s);w+=h;det+=.5*(log(h)-LOG2PI);
            for(int j=0;j<2;++j){
                double d=r.y-delta+(j?-s:s);
                u[j]+=h*d;v[j]+=h*d*d;
            }
        }
        for(int j=0;j<2;++j){
            total[j]=det+.5*(LOG2PI-log(w))-.5*(v[j]-u[j]*u[j]/w);
            out[j]=total[j];out[2+j]=u[j]/w;
        }
        return lse(total[0],total[1])-log(2.);
    }
    // p: P (yr), e, phase (cycles), mass ratio, J_a, J_b, five normals,
    // three reserved entries, two sets of seven orbit elements.
    // Additional inputs: 28 log alpha proposal width correction, 29 upper
    // inner mass fraction. The sky and RV transforms never use fitted data twice.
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
                double sig=p[4+B],w=1./sqrt(sig*sig+r.err*r.err+extra[j*2]*extra[j*2]);det+=log(w);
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
            double a=H[j][L]+(j>=6?p[j]:p[30+j]);
            for(int k=j+1;k<L;++k)a-=H[j][k]*beta[k];
            beta[j]=a/H[j][j];o[21+j]=beta[j];
        }
        // Change of density for all observed Gaia positions, with the
        // auxiliary Gaussian proposal evaluated at the selected coefficients.
        double correction=0.;
        if(p[11]>0.){
            double var[390],delta[390];
            for(int i=0;i<ng;++i){
                const Visit& r=list[i];const Line& row=X[i];double z=row[L];
                for(int l=0;l<L;++l)z-=row[l]*beta[l];
                double s=p[4+int(r.host)];
                var[i]=s*s+r.err*r.err;
                double g=var[i]+extra[2*i]*extra[2*i];
                delta[i]=z*sqrt(g);
                correction+=.5*(LOG2PI+log(g)+z*z);
            }
            for(int i=0;i<ng;++i){
                int j=int(extra[2*i+1])-1;
                if(j>=0&&j<i)continue;
                double a=var[i],u=delta[i];
                if(j>=0){
                    double b=var[j],v=delta[j],c=.04,det2=a*b-c*c;
                    double d=(u*u*b-2.*u*v*c+v*v*a)/det2;
                    correction-=LOG2PI+.5*log(det2)+3.*log1p(.25*d);
                }else if(p[11]==3.){
                    auto norm=[&](double s){return -.5*(LOG2PI+log(s)+u*u/s);};
                    correction+=lse(log(.969)+norm(a),lse(log(.028)+norm(a+25.),log(.003)+norm(a+14400.)));
                }else{
                    // Student t, 4 degrees of freedom, scale sqrt(a).
                    correction+=log(.375)-.5*log(a)-2.5*log1p(.25*u*u/a);
                }
            }
        }
        double pi=beta[6],a=beta[7],b=beta[8],c=beta[9],d=beta[10];
        if(pi<475.||pi>525.)return bad;
        double xx=a*a+c*c,yy=b*b+d*d,xy=a*b+c*d;
        double rr=.5*(xx+yy+hypot(xx-yy,2.*xy));
        double axis=sqrt(rr),ci=(a*d-b*c)/rr;
        if(abs(ci)>=1.)return bad;
        double M=pow(axis/pi,3)/(p[0]*p[0]);
        if(M<.035||M>.10)return bad;
        double u=M/(1.+q),v=M*q/(1.+q);
        double fa=ap?p[17]/(pi*cbrt(u*pow(p[14]/Y,2))):0.;
        double fb=bp?p[24]/(pi*cbrt(v*pow(p[21]/Y,2))):0.;
        if(ap&&(fa<.001||fa>p[29]))return bad;
        if(bp&&(fb<.001||fb>p[29]))return bad;
        // z is the third row of an orthogonal pair, up to the ascending node.
        double z1=sqrt(max(0.,rr-xx)),z2=sqrt(max(0.,rr-yy));
        if(z1>z2)z2=-xy/z1;else z1=-xy/z2;
        double prior=log(3./(50.*log(.10/.035)*T*T*rr*rr*(1.-ci*ci)))+p[28];
        double lrv=velocities(wide,sa,sb,ap,bp,pi,z1,z2,o+32);
        o[2]=axis;o[3]=ci;o[4]=u*J;o[5]=v*J;
        o[6]=fa*u*J;o[7]=fb*v*J;o[8]=prior;o[9]=lrv;
        o[36]=correction;o[37]=z1;o[38]=z2;
        return o[1]+prior+lrv+correction;
    }
};
}
extern "C" {
lu::Joint* lu_data(int a,int b,int c,int d,const double* x,const double* w,const double* v,const double* e){
    return new lu::Joint(a,b,c,d,x,w,v,e);
}
void lu_free(lu::Joint* s){delete s;}
double lu_eval(const lu::Joint* s,const double* u,int model,double* q){return s->eval(u,model,q);}
}
