// Inherit the tested angular and velocity conventions, eccentric-anomaly
// solver and Delaunay prior from the survey. The observation channels here
// also include C-A, C absolute scans, direct B RVs and a differential RV.
#include "../lib/orbit.cpp"
namespace {
double arc(double *o,const double *d,const double *x,const char *host,double *meta,int proposal){
    int n=int(d[0]);double ref=d[1],pivot=d[2],mc=d[3],ce=d[4],cn=d[5];d+=6;
    double ma=x[6],mb=x[7],plx=x[8],zc=x[9],tot=ma+mb/MJ,fb=mb/(MJ*tot),fc=mc/(tot+mc);
    if(plx<2.||plx>25.||ma<.3||ma>4.||mb<3.||mb>150.)return INVALID;
    const double ds=std::hypot(x[0],x[1])/plx,rad=ds*std::hypot(1.,x[4]);
    double esc=TWOPI*std::sqrt(2.*tot/rad),z=x[4]*ds,vz=x[5]*esc;
    State orbit{};orbit.r={x[0]/plx,x[1]/plx,z};orbit.v={x[2]/plx,x[3]/plx,vz};
    double dc=std::hypot(ce,cn)/plx;
    double om=0.,omB=TWOPI*TWOPI*tot/(rad*rad*rad),dr=orbit.r.dot(orbit.v)/(rad*rad);
    if(mc>0.)om=TWOPI*TWOPI*(tot+mc)/std::pow(dc*std::hypot(1.,zc),3.);
    // Only the proposal uses a local series. Always use exact two-body
    // propagation in the target. The separate wide tertiary is a constant
    // acceleration with a free linear sky track, as in the earlier test.
    const bool bound=orbit.init(tot,2.,proposal==2?100000.:2000.);
    if(!bound && proposal==0)return INVALID;
    double logprior=0.;
    if(proposal==0)logprior=orbit.logprior(plx)+std::log(ds*esc);
    int nh=0;Inner add[2];
    while(host[nh]){
        add[nh].init(x+10+7*nh,host[nh]=='A',ma,mb,plx);nh++;
    }
    if(meta!=nullptr){
        meta[0]=orbit.a;meta[1]=orbit.e;
        for(int j=0;j<nh;j++){meta[2+3*j]=add[j].p;meta[3+3*j]=add[j].m;meta[4+3*j]=add[j].alpha;}
    }
    for(int i=0;i<n;i++,d+=6){
        double t=d[0],ue=d[1],un=d[2],pf=d[3];int cat=(int)d[4];
        const double r=(t-ref)/YR;
        auto at=[&](double time, int k)->double{
            double a,b,v;
            if(proposal==1){
                double h=(time-pivot)/YR;
                auto crd=[&](double u,double w){
                    return u+h*w-.5*h*h*omB*(u+h/3.*(w-3.*dr*u));
                };
                a=crd(orbit.r.x,orbit.v.x);b=crd(orbit.r.y,orbit.v.y);
                v=(vz-h*omB*(z+.5*h*(vz-3.*dr*z)))*(AU/(86400.*YR));
            }else orbit.get(time-pivot,a,b,v);
            double pos=(a*ue+b*un)*plx,term=-.5*om*(ce*ue+cn*un)*r*r;
            double zz=pf*plx;
            switch(k){
                case 0:zz+=pos;break;                              // B - A
                case 1:zz+=fb*pos+term;break;                      // C - A
                case 2:case 3:zz-=fb*pos+fc*term;break;            // A Gaia/Hip
                case 4:zz+=(1.-fc)*term;break;                     // C Gaia
                case 5:zz=-fb*v+fc*om*dc*zc*r*AU/(YR*86400.);break;
                case 6:zz=(1.-fb)*v+fc*om*dc*zc*r*AU/(YR*86400.);break;
                case 8: // direct B-A speed, only in the separate calibration stress runs
                case 7:zz=v;break;                                 // RV(B) - RV(A)
            }
            for(int j=0;j<nh;j++){
                auto &p=add[j];
                if((k>0&&k<4&&!p.A)||k==4||(k==5&&!p.A)||(k==6&&p.A))continue;
                p.get(time-ref,a,b,v);
                if(k<4)zz+=(k>=2?-1.:1.)*(a*ue+b*un);
                else zz+=(k==5?-v:v);
            }
            return zz;
        };
        o[i]=at(t,cat);
        if(cat==7)o[i]-=at(d[5],cat);
    }
    return logprior;
}
}
extern "C" void series(int n,int q,const double *d,const double *x,const char *h,double *out,double *meta,double *weights,int rough){
    for(int i=0;i<n;i++){
        weights[i]=arc(out,d,x,h,meta,rough);
        out+=(int)d[0];x+=q;meta+=8;
    }
}
