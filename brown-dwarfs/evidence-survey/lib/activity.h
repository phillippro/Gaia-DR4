// Included inside Data when BD_ACTIVITY is defined. Exact Gaussian marginal
// likelihood. The first state is a stationary damped cosine with two real
// components. Rotation frequency zero recovers the scalar exponential kernel.
// Offset has a common improper flat prior. Other columns are multiplied by
// their prior scales on input and have independent N(0,1) coefficients.
// response = model-observations, so a positive fitted coefficient enters
// with the opposite sign in a predicted observation.
static constexpr int AN=10;
struct Activity {
    double c,s,r;
    double basis[AN-2];
    int J;
};
std::vector<Activity> rows;
void set_activity(const double *p,int n) {
    assert(n==nr);
    rows.resize(n);
    for(int i=0;i<n;++i){
        auto &a=rows[i];a.c=*p++;a.s=*p++;a.r=*p++;a.J=int(*p++);
        assert(a.J>=0 && a.J<=AN-2 && a.r>=0. && a.r<=1.);
        for(auto &v:a.basis)v=*p++;
        if(i && rv[i].id==rv[i-1].id)assert(a.J==rows[i-1].J);
    }
}
double act_eval(const double *z,const double *s,double &logdet,double *parts=nullptr) const {
    double q=0.;logdet=0.;
    for(int i=0;i<nr;){
        const int id=rv[i].id,J=rows[i].J+2;
        const double origin=z[i]-rv[i].y;
        double v=sq(s[6+id]),r=v*s[3],w=v-r;
        double A=r,B=0.,D=r,h[AN]={},g[AN]={},H[AN][AN]={};
        double ld=0.;
        for(int j=1;j<J-1;++j)H[j][j]=1.;
        do{
            const auto &a=rows[i];
            double c=a.c,b=a.s,decay2=a.r;
#ifdef BD_SPIN
            // A coefficient below -1 flags a stored positive time interval,
            // in days. Gaia keeps its original short-memory prescription.
            if(c < -1.5){
                const double dt=b;
                const double p=s[6+nj],tau=s[7+nj];
                assert(dt>=0. && p>0. && tau>0.);
                const double a0=std::exp(-dt/tau),theta=TWOPI*dt/p;
                c=a0*std::cos(theta);b=a0*std::sin(theta);decay2=a0*a0;
            }
#endif
            double C=c*A-b*B,E=c*B-b*D,F=b*A+c*B,G=b*B+c*D;
            A=C*c-E*b+r*(1.-decay2);
            B=C*b+E*c;
            D=F*b+G*c+r*(1.-decay2);
            const double V=A+rv[i].s2+w,iv=1./V;
            const double ka=A*iv,kb=B*iv;
            A-=A*ka;D-=B*kb;B-=B*ka;
            ld+=std::log(V);
            double l[AN];l[0]=1.;
            for(int j=1;j<J-1;++j)l[j]=a.basis[j-1];
            l[J-1]=z[i]-rv[i].y-origin;
            for(int j=0;j<J;++j){
                const double e=c*h[j]-b*g[j],f=b*h[j]+c*g[j];
                l[j]-=e;
                h[j]=e+ka*l[j];g[j]=f+kb*l[j];
                const double s0=l[j]*iv;
                for(int k=0;k<=j;++k)H[j][k]+=s0*l[k];
            }
            ++i;
        }while(i<nr && rv[i].id==id);
        // Cholesky elimination gives both the determinant and residual sum.
        for(int k=0;k<J-1;++k){
            if(!(H[k][k]>0.))return 1.e100;
            ld+=std::log(H[k][k]);
            for(int j=k+1;j<J;++j){
                const double g0=H[j][k]/H[k][k];
                for(int t=k+1;t<=j;++t)H[j][t]-=g0*H[t][k];
            }
        }
        q+=H[J-1][J-1];logdet+=ld;
        if(parts){parts[id*2]=H[J-1][J-1];parts[id*2+1]=ld;}
    }
    return q;
}
