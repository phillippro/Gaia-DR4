// A map represents *all* positions in a field. Cubic B splines in both
// coordinates and log per-axis uncertainty follow scipy.ndimage reflect.
// Coefficients are owned by the Python model until its release.
    struct Field {
        const float *v=nullptr;
        int n,b;
        double east,north,h,l0,dl,base,eta;
        static int index(int a,int m){
            return a<0?-1-a:(a>=m?2*m-a-1:a);
        }
        static int weights(double q,double *w){
            const int i=std::floor(q);
            const double u=q-i,t=1.-u;
            w[0]=t*t*t/6.;w[3]=u*u*u/6.;
            w[1]=(4.+u*u*(3.*u-6.))/6.;
            w[2]=(4.+t*t*(3.*t-6.))/6.;
            return i-1;
        }
        double logp(double x,double y,double s)const{
            const double X=(x-east)/h,Y=(y-north)/h;
            if(X<-.5||Y<-.5||X>n-.5||Y>n-.5)return std::log(eta);
            const double L=(.5*std::log(sq(s)+sq(base))-l0)/dl;
            if(!(L>=1. && L<=b-2.))return -1.e100;
            double wx[4],wy[4],wl[4];
            const int i=weights(X,wx),j=weights(Y,wy),k=weights(L,wl);
            double sum=0.;
            for(int a=0;a<4;++a){
                const float *page=v+size_t(k+a)*n*n;
                double q=0.;
                for(int c=0;c<4;++c){
                    const float *r=page+index(j+c,n)*n;
                    double g=0.;
                    for(int t=0;t<4;++t)g+=r[index(i+t,n)]*wx[t];
                    q+=wy[c]*g;
                }
                sum+=wl[a]*q;
            }
            return std::log(eta+(1.-eta)*std::exp(sum));
        }
    };
    Field fields[128];
    int displacement[64]={};
    void field(int i,const float *v,const double *p,int slot){
        assert(i>=0 && i<ni && im[i].twod && im[i].cam<ngr && !fields[i].v);
        assert(p[0]>4. && p[1]>5. && p[4]>0. && p[6]>0. && p[7]>0. && p[8]>0. && p[8]<1.);
        fields[i]={v,int(p[0]),int(p[1]),p[2],p[3],p[4],p[5],p[6],p[7],p[8]};
        const int group=im[i].cam;
        assert(!displacement[group]||displacement[group]==slot+1);
        displacement[group]=slot+1;
    }
