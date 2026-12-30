// At most one extra Gaussian perturbation per configured RV series. Its
// night is latent and integrates uniformly over the whole series. The
// nominal branch and the failure branch have equal prior probability.
// This routine is for a scalar exponential kernel only, no spin covariance.
double glitch[64]={};
void robust_rv(const double *v,int n){
    assert(n==nj && n<=64);
    for(int j=0;j<n;++j){assert(v[j]>=0.);glitch[j]=v[j];}
}
struct Record {
    double coef,inv,gain,b[AN];
};
double mixture_eval(const double *z,const double *s,double &ld,double *parts=nullptr,double *extra=nullptr) const {
    Record rec[320]; // each instrument is a separate covariance block
    double q=0.;ld=0.;
    for(int i=0;i<nr;){
        const int first=i,id=rv[i].id,J=rows[i].J+2;
        const double origin=z[i]-rv[i].y;
        const double var=sq(s[6+id]),r=var*s[3],w=var-r;
        double v=r,x[AN]={},H[AN][AN]={},det=0.;
        for(int j=1;j<J-1;++j)H[j][j]=1.;
        do {
            assert(i-first<320);
            auto &a=rows[i];auto &u=rec[i-first];
            assert(a.s==0. && a.c>=0. && a.c<=1.);
            u.coef=a.c;v=a.r*v+(1.-a.r)*r;
            u.inv=1./(v+rv[i].s2+w);
            u.gain=v*u.inv;v*=1.-u.gain;det-=std::log(u.inv);
            u.b[0]=1.;u.b[J-1]=z[i]-rv[i].y-origin;
            for(int j=1;j<J-1;++j)u.b[j]=a.basis[j-1];
            for(int j=0;j<J;++j){
                const double h=u.coef*x[j];u.b[j]-=h;
                x[j]=h+u.gain*u.b[j];
                for(int k=0;k<=j;++k)H[j][k]+=u.inv*u.b[j]*u.b[k];
            }
            ++i;
        }while(i<nr && rv[i].id==id);
        const int n=i-first;
        // Cholesky of the offset and nuisance normal equations. Last
        // row contains the projected data vector and its squared length.
        for(int j=0;j<J-1;++j){
            if(!(H[j][j]>0.))return 1.e100;
            det+=std::log(H[j][j]);
            H[j][j]=std::sqrt(H[j][j]);
            for(int k=j+1;k<J;++k){
                const double c=H[k][j]/=H[j][j];
                for(int l=j+1;l<=k;++l)H[k][l]-=c*H[l][j];
            }
        }
        double chi=H[J-1][J-1];
        if(glitch[id]>0. && n>1){
            // Twice-differentiated adjoint of scalar OU innovations.
            // Compute the projected precision diagonal and score for
            // every individual omission together in a single sweep.
            double D=0.,back[AN]={},weights[320],top=0.;
            const double s2=sq(glitch[id]);
            for(int k=n-1;k>=0;--k){
                auto &u=rec[k];double col[AN],prec=u.inv+sq(u.gain)*D;
                D=sq(u.coef)*(u.inv+sq(1.-u.gain)*D);
                for(int j=0;j<J;++j){
                    const double a=u.inv*u.b[j];
                    col[j]=a+u.gain*back[j];
                    back[j]=u.coef*((1.-u.gain)*back[j]-a);
                    for(int l=0;l<j;++l)col[j]-=H[j][l]*col[l];
                    if(j<J-1){col[j]/=H[j][j];prec-=sq(col[j]);}
                }
                if(!(prec>0.))return 1.e100;
                const double U=1.+s2*prec;
                const double ratio=.5*(s2*sq(col[J-1])/U-std::log(U));
                weights[k]=ratio;
                top=std::max(top,ratio);
            }
            double val=std::exp(-top);
            for(int k=0;k<n;++k)val+=std::exp(weights[k]-top)/n;
            const double shift=top+std::log(.5*val);
            chi-=2.*shift;
            if(extra){
                for(int k=0;k<n;++k)
                    extra[first+k]=std::exp(weights[k]-top)/(n*val);
            }
        }
        q+=chi;ld+=det;
        if(parts){parts[2*id]=chi;parts[2*id+1]=det;}
    }
    return q;
}
