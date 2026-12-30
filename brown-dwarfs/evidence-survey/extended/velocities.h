    // Part of Joint. Compile via extended/build.sh only. Input lengths
    // in mas, velocities in km/s. For a resolved close orbit the unknown
    // line-of-sight projection is fixed up to a common reflection.
    double linkedrv(const Orbit& outer,const Signal& sa,bool ap,
                    const double* p,const double* beta,double* o)const {
        if(nr==0)return 0.;
        double x=beta[7],y=beta[8],u=beta[9],v=beta[10];
        double a=x*x+u*u,b=y*y+v*v,c=x*y+u*v;
        double radius2=.5*(a+b+hypot(a-b,2*c));
        double Z=sqrt(max(0.,radius2-a)),W=sqrt(max(0.,radius2-b));
        if(c>0.)W=-W;
#ifdef BD_ANCHOR_PAIR
        // The smaller missing coordinate can suffer loss of precision
        // in radius^2-a. Use the exact orthogonality relation ZW=-c.
        if(abs(W)>Z && W!=0.)Z=-c/W;else if(Z>0.)W=-c/Z;
#endif
        double inv=KV/beta[6],f=p[3]/(1.+p[3]);
        // The anchor build accumulates sums of squares about their means.
        double L[2]={},ss[10]{},m[2][10]{},yy[2][10]{};
        double norm=-.5*(nr-nzero)*LOG2PI;
        for(const Vel& r:rv) {
            int k=r.group;
            double D=1./(r.s*r.s+p[49+k]*p[49+k]);
            ss[k]+=D;norm+=.5*log(D);
            double X,Y,dX,dY;
            outer.get(r.t,X,Y,dX,dY);
            double base=r.y-(ap?sa.speed(r.t)*inv:0.);
            double off=f*(Z*dX+W*dY)*inv;
            for(int j=0;j<2;++j){
                double e=base+(j?-off:off);
#ifdef BD_ANCHOR_PAIR
                double d=e-m[j][k];
                m[j][k]+=(D/ss[k])*d;
                yy[j][k]+=D*d*(e-m[j][k]);
#else
                m[j][k]+=e*D;yy[j][k]+=e*e*D;
#endif
            }
        }
        for(int k=0;k<nzero;++k) {
            norm-=.5*log(ss[k]);
#ifdef BD_ANCHOR_PAIR
            for(int j=0;j<2;++j)L[j]-=.5*yy[j][k];
#else
            for(int j=0;j<2;++j)L[j]-=.5*(yy[j][k]-m[j][k]*m[j][k]/ss[k]);
#endif
        }
        double t=max(L[0],L[1]);
        double h=1./(1.+exp(L[1]-L[0]));
        for(int k=0;k<nzero;++k){
            o[52+k]=h*m[0][k]+(1.-h)*m[1][k];
#ifndef BD_ANCHOR_PAIR
            o[52+k]/=ss[k];
#endif
        }
        o[61]=h;
        return norm+t+log(.5*(exp(L[0]-t)+exp(L[1]-t)));
    }
    // Fit a single velocity zero point and Gaussian coefficients at an
    // established short period of A. Fixed P,e,T only, no radial-velocity
    // amplitude inferred from the catalogue is imposed on the epochs.
    double conditioned(const Signal& sa,bool ap,const double* p,double* o)const{
        if(nr==0)return 0.;
        if(nzero!=1)return bad;
        Orbit bin(meta[9],meta[10],-meta[11]/meta[9]);
        double sigma=meta[9]<4.?40.:5.;
        double factor=sigma*meta[9]/T;
        double norm=-.5*(nr-1)*LOG2PI;
        double a=0.,b=0.,c=0.,x=0.,y=0.,z=0.,d=0.,e=0.,f=0.,k=0.;
        for(auto& r:rv){
            double t,u,v,w;bin.get(r.t,t,u,v,w);v*=factor;w*=factor;
            double err=r.y-(ap?sa.speed(r.t)*KV:0.);
            double h=1./(r.s*r.s+p[49]*p[49]);
            a+=h;b+=v*h;c+=w*h;d+=h*err;e+=h*err*v;f+=h*err*w;
            x+=h*v*v;y+=h*w*w;z+=h*v*w;k+=h*err*err;
            norm+=.5*log(h);
        }
        x+=1.-b*b/a;y+=1.-c*c/a;z-=b*c/a;
        k-=d*d/a;e-=d*b/a;f-=d*c/a;
        double det=x*y-z*z;
        if(!(det>0.))return bad;
        double s=(y*e-z*f)/det,t=(x*f-z*e)/det;
        o[52]=(d-s*b-t*c)/a;o[53]=s*sigma;o[54]=t*sigma;
        return norm-.5*(log(a)+log(det)+k-s*e-t*f);
    }
