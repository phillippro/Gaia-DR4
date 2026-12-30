// Projected noise likelihood for simultaneous inner companions on wide pairs.
// Each independent block may constrain either orbit, or both in B minus A.
#include "../al189/both.cpp"
extern "C" double joint_wide(const double* data,const double* p,double* out) {
    const double pi=data[0];const int nb=int(data[1]);data+=2;
    const Orbit A(p+6,nullptr),B(p+14,p+22);
    double Q=0.,g=0.,h=0.,logz=0.,qb[6]={},gb[6]={},hb[6]={};
    int n=0,w=0;
    for(int k=0;k<nb;k++){
        n=int(data[0]);w=int(data[1]);logz+=data[2];int type=int(data[3]);data+=4;
        if(n>256 || n<1 || w<1 || w>=n || nb>6)return -1e100;
        // 0 primary AL, 1 B AL, 2 velocity A, 3 velocity B, 4 relative IR
        bool vel=type==2||type==3;
        bool useA=(type==0||type==2||type==4)&&A.on;
        bool useB=(type==1||type==3||type==4)&&B.on;
        double f[256];
        if(useA||useB)for(int i=0;i<n;++i){
            const double* z=data+3*i;
            f[i]=(useA?A(z[0],z[1],z[2],type==4,vel)*(type==4?-1.:1.):0.)+
                 (useB?B(z[0],z[1],z[2],type==4,vel):0.);
        }
        data+=3*n;const double* z=data+3*w;
        for(int a=0;a<w;a++,z+=n,data+=3){
            double d=0.;
            if(useA||useB)for(int i=0;i<n;i++)d+=z[i]*f[i];
            double r=data[0]-(vel?d:pi*d);
            double c=vel?0.:data[1]+d;
            const double v=1.+p[k]*p[k]*data[2];
            logz-=.5*std::log(v);
            qb[k]+=r*r/v;hb[k]+=c*c/v;gb[k]+=c*r/v;
        }
        data+=n*w;Q+=qb[k];g+=gb[k];h+=hb[k];
    }
    double corr=g/h;logz+=.5*(std::log(tau/h)-Q+g*corr);
    out[0]=pi+corr;out[1]=1./std::sqrt(h);out[2]=Q-g*corr;
    for(int k=0;k<6;k++)out[k+3]=qb[k]-2*gb[k]*corr+hb[k]*corr*corr;
    out[9]=A.m;out[10]=B.m;out[11]=A.a*out[0];out[12]=B.a*out[0];out[13]=A.K;out[14]=B.K;
    out[15]=B.aG*out[0];out[16]=B.aK*out[0];
    return logz;
}
