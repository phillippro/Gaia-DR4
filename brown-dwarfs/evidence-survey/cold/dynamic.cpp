// Two simultaneous, independent Keplerian photocentre signals. The first
// L Gaussian columns are precomputed, the final four per free orbit are
// supplied at evaluation time. This wrapper is for scan-only fits.
#define BD_EXTRA_PAIR
#define BD_ABS_PLATES
#include "../paired/model.cpp"
extern "C" void wd_attach_plate(pairs::Joint* s, int n, const double* Linv){
    s->ntail=n;
    s->plate.assign(Linv,Linv+n*n);
    s->plate_logdet=0.;
    for(int i=0;i<n;++i)s->plate_logdet+=log(Linv[i*n+i]);
}
extern "C" double wd_sky(pairs::Joint* s, const double* z,int host,const double* p,int mask,double* o) {
    if(s->nr||s->ni||s->law||s->layout==11||host>3)return two::bad;
    int m=s->nc-4*((host&1)+(host>>1));
    if(m<0)return two::bad;
    for(int h=0;h<2;++h){
        if(!(host&(1<<h)))continue;
        auto u=z+h*4;
        two::Orbit orb(u[0],u[1],u[2]);
        for(int j=0;j<s->ng;++j){
            auto a=&s->aux[j*s->nc+m];auto& r=s->obs[j];
            if(int(r.b)!=h){std::fill_n(a,4,0.);continue;}
            double x,y,dx,dy;
            orb.get(r.t,x,y,dx,dy);
            // For non-Gaia epochs the unused inflation slot holds a
            // fixed colour-dependent change in photocentre amplitude.
            double scale=r.d*u[3]*(j>=s->ng-s->ntail?1.+r.inflate:1.);
            a[0]=r.e*x*scale;a[1]=r.e*y*scale;a[2]=r.n*x*scale;a[3]=r.n*y*scale;
        }
        m+=4;
    }
    return ps_eval(s,p,mask,o);
}
extern "C" double wd_velocity(const double* r,int n,int g,const double* p,double* out){
    // t in barycentric days (from the RV reference time), velocities m/s.
    // p = period, e, Tperi, stellar periastron argument, K, jitters.
    using namespace two;
    if(g<1||g>8||n<=g||p[0]<=0.||p[1]>=1.)return bad;
    Orbit q(p[0],p[1],-p[2]/p[0]);
    double A=p[4]*q.c/q.k*sin(p[3]),B=p[4]*q.c/q.k*cos(p[3]);
    double U[8]{},V[8]{},D[8]{},N[8]{},L[8]{};
    for(int i=0;i<n;++i,r+=4){
        int j=int(r[3]);
        if(j<0||j>=g)return bad;
        double x,y,dx,dy;q.get(r[0],x,y,dx,dy);
        double e=r[1]-A*dx-B*dy,w=1./(r[2]*r[2]+p[5+j]*p[5+j]);
        U[j]+=w;V[j]+=e*w;D[j]+=e*e*w;N[j]+=1.;L[j]+=log(w);
    }
    double z=0.;
    for(int j=0;j<g;j++){
        if(U[j]<=0.)return bad;
        double off=V[j]/U[j],rss=D[j]-V[j]*off;
        out[j]=off;out[8+j]=rss;out[16+j]=.5*(L[j]-log(U[j])-rss-(N[j]-1.)*LOG2PI);
        z+=out[16+j];
    }
    return z;
}
