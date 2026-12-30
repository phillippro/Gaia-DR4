    // Ground velocities are in km/s. Remove one constant per instrument.
    // Integrate a common pair of Gaussian coefficients for unmodelled
    // long trends separately from an additional physical orbit.
    double trend(const Signal& sa,bool ap,const double* p,double* o)const {
        if(!nr)return 0.;
        long double sum[10][4]{},H[3][3]{};
        double z=-.5*(nr-nzero)*LOG2PI;
        for(const auto &r:rv){
            int k=r.group;
            double dt=r.t/Y-p[10];
            long double w=1./(r.s*r.s+p[49+k]*p[49+k]);
            long double b[3]={p[11]*dt,.5*p[12]*dt*dt,r.y-(ap?sa.speed(r.t)*KV:0.)};
            z+=.5*log((double)w);sum[k][3]+=w;
            for(int i=0;i<3;++i) {
                sum[k][i]+=w*b[i];
                for(int j=i;j<3;++j)H[i][j]+=w*b[i]*b[j];
            }
        }
        for(int k=0;k<nzero;++k){
            long double *u=sum[k];z-=.5*log((double)u[3]);
            for(int i=0;i<3;++i)for(int j=i;j<3;++j)H[i][j]-=u[i]*u[j]/u[3];
        }
        long double a=H[0][0]+1.,b=H[1][1]+1.,c=H[0][1],d=H[0][2],e=H[1][2];
        long double det=a*b-c*c;
        if(det<=0.)return bad;
        long double x=(d*b-e*c)/det,y=(e*a-d*c)/det;
        for(int k=0;k<nzero;++k){
            long double *u=sum[k];
            o[52+k]=(u[2]-u[1]*y-u[0]*x)/u[3];
        }
        o[60]=x*p[11];o[61]=y*p[12];
        return z-.5*log((double)det)-.5*(H[2][2]-d*x-e*y);
    }
