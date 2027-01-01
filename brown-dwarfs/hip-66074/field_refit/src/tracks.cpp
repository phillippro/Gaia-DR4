// Diagnostic projections of the fitted osculating elements. For a recoil
// ablation the subsystem mass, common motion and wide orbit all stay fixed.
#include "orbit.hpp"
#include <thread>
using namespace hier;
extern "C" void tracks(int n,int nt,int cd,int mode,int threads,const double*rotation,
                      const double*p,const double*b,const double*epochs,double*out){
    Rot B;B.load(rotation);
    auto work=[&](int id){
        for(int l=n*id/threads;l<n*(id+1)/threads;l++){
            Input q;if(!q.setup(p+30*l,cd,B))continue;
            Joint w(q,b+11*l);
            for(int k=0;k<nt;k++){
                const double*d=epochs+10*k;double t=d[1];
                if(mode==0){
                    int kind=int(d[0]);
                    double*y=out+2*(nt*l+k);
                    y[0]=y[1]=0.;
                    for(int j=0;j<2;j++){
                        if(kind!=2&&j!=(kind==3?1:kind))continue;
                        auto sky=[&](double beta){
                            Vec a=w.eval(j,t,beta,true).r;
                            if(kind==2){
                                a=a-Vec{d[7],d[8],d[9]};
                                return (2.*j-1.)*MAS*(a.x*d[2]+a.y*d[3])/a.z;
                            }
                            a=q.rot[j].to(a);
                            return MAS*(a.x*d[2]+a.y*d[3]+d[4])/(a.z-d[9]);
                        };
                        double light=kind>1&&j==1?q.external:q.lum[j];
                        y[j]=sky(light)-sky(q.o[j].mfrac);
                    }
                }else{
                    auto A=w.eval(0,t,0.,true),L=w.eval(1,t,0.,true);
                    auto U=w.eval(0,t,q.o[0].mfrac,true),Vb=w.eval(1,t,q.o[1].mfrac,true);
                    auto S=w.eval(1,t,1.,true);
                    auto rv=[](State a){return V*a.r.dot(a.v)/a.r.len();};
                    auto project=[&](Vec a){
                        a=a-Vec{d[7],d[8],d[9]};return a*(MAS/a.z);
                    };
                    Vec d1=project(A.r),d2=project(L.r),d3=project(S.r),ca=project(U.r),cb=project(Vb.r);
                    double*y=out+18*(nt*l+k);
                    y[0]=rv(A);y[1]=rv(L);y[2]=rv(U);y[3]=rv(Vb);
                    y[4]=rv(S)-y[1];
                    Vec rel=d2*(1.-q.external)+d3*q.external-d1;
                    Vec wide=cb-ca;Vec relB=d3-d2;
                    y[5]=rel.x;y[6]=rel.y;y[7]=wide.x;y[8]=wide.y;
                    y[9]=relB.x;y[10]=relB.y;
                    auto local=[](Vec a){return a*(MAS/a.z);};
                    Vec gA=local(A.r)-local(U.r);
                    Vec gB=local(B.to(L.r))*(1.-q.lum[1])+local(B.to(S.r))*q.lum[1]-local(B.to(Vb.r));
                    y[11]=gA.x;y[12]=gA.y;y[13]=gB.x;y[14]=gB.y;
                    y[15]=y[1]-y[0];y[16]=y[0]-y[2];y[17]=y[1]-y[3];
                }
            }
        }
    };
    std::vector<std::thread> pool;
    for(int i=1;i<threads;i++)pool.emplace_back(work,i);
    work(0);for(auto&u:pool)u.join();
}
