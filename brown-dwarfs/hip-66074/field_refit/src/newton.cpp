// Direct 2/3/4-body prediction. The proposal defines only osculating
// states at one epoch. Dynamics here include all pairwise interactions.
#include "orbit.hpp"
#include <thread>
#include <atomic>
extern "C" int march(const double*,int,double,double,int,const double*,const int*,double*,double*);
using namespace hier;
struct Event {double s;int body,j,index;double weight;};
struct Direct {
    int n,nr;
    const double *a,*r;
    Rot rb;
    double tol;
    bool cd;
    int diagnostic=0;
    void run(const double*p,const double*b,double*out,double*err)const{
        std::fill_n(err,4,0.);std::fill_n(out,n+nr,0.);
        Input q;
        if(!q.setup(p,cd,rb)){err[0]=-1.;return;}
        Joint w(q,b);
        auto&o=w.a[0].outer;
        State com={w.a[0].pos+o.r*q.f,w.a[0].vel+o.v*q.f};
        double initial[4*7]={};
        int first[2],nb=0;
        for(int j=0;j<2;j++){
            first[j]=nb;
            auto&m=q.o[j];
            const double k=w.a[j].share;
            for(int l=0;l<=(m.second>0.);l++){
                State d=m.at(j?-q.btime:0.,l);
                double*t=initial+7*nb++;
                t[0]=l?m.second:m.primary;
                (o.r*k+d.r).write(t+1);(o.v*k+d.v).write(t+4);
            }
        }
        std::vector<Event> req;req.reserve(2*(n+nr));
        auto add=[&](int i,int j,double t,double light,double sign){
            for(int z=0;z<=(light>0.);z++){
                // First light-time estimate for the individual emitting
                // star. A residual Newton step follows the integration.
                auto initial=w.eval(j,t,z,true);
                double s=t-(initial.r.len()-w.a[0].d)/C;
                req.push_back({s,first[j]+z,j,i,sign*(z?light:1.-light)});
            }
        };
        for(int i=0;i<n;i++){
            const double *d=a+i*10;
            int kind=int(d[0]);
            if(kind==2){add(i,0,d[1],response(q,0,kind,diagnostic),-1.);add(i,1,d[1],response(q,1,kind,diagnostic),1.);}
            else{int j=kind==3?1:kind;add(i,j,d[1],response(q,j,kind,diagnostic),1.);}
        }
        for(int i=0;i<nr;i++)add(n+i,int(r[i*6]),r[i*6+2],0.,1.);
        auto order=[](const Event&x,const Event&y){
            if((x.s<0.)!=(y.s<0.))return x.s<0.;
            return std::abs(x.s)<std::abs(y.s);
        };
        std::sort(req.begin(),req.end(),order);
        int m=req.size(),cut=0;
        std::vector<double> times(m),state(6*m);std::vector<int> bodies(m);
        for(int i=0;i<m;i++){times[i]=req[i].s;bodies[i]=req[i].body;cut+=(times[i]<0.);}
        for(int k=0;k<2;k++){
            int start=k?cut:0,len=k?m-cut:cut;
            int rc=march(initial,nb,GM,tol,len,times.data()+start,bodies.data()+start,state.data()+start*6,err);
            if(rc){err[0]=-2.;return;}
        }
        for(int l=0;l<m;l++){
            const auto&e=req[l];int i=e.index,j=e.j;
            double*s=state.data()+6*l;
            Vec x=com.r+com.v*e.s+Vec{s[0],s[1],s[2]},v=com.v+Vec{s[3],s[4],s[5]};
            double t=i<n?a[10*i+1]:r[6*(i-n)+2];
            double next=(t-e.s-(x.len()-w.a[0].d)/C)/(1.+v.dot(x)/(C*x.len()));
            err[2]=std::max(err[2],std::abs(next));
            x=x+v*next;
            if(i>=n){
                out[i]=V*v.dot(x)/x.len();
                // Bound for a possible extra light-time correction to RV.
                double ac=w.a[j].outer.mu*std::abs(w.a[j].share)/sq(o.r0);
                if(q.o[j].second>0.)ac+=GM*q.o[j].second/sq(q.o[j].arel*(1.-q.o[j].e));
                err[3]=std::max(err[3],V*std::abs(next)*ac);
            }else{
                const double*d=a+10*i;int kind=int(d[0]);
                if(kind==2){
                    x=x-Vec{d[7],d[8],d[9]};
                    out[i]+=e.weight*MAS*(d[2]*x.x+d[3]*x.y)/x.z;
                }else{
                    auto h=q.rot[j].to(x);
                    out[i]+=e.weight*MAS*(d[2]*h.x+d[3]*h.y+d[4])/(h.z-d[9]);
                }
            }
        }
    }
};
extern "C" void trajectory_test(int mask,int nrow,int threads,int cd,int n,int nr,double eps,const double*rot,
    const double*obs,const double*rv,const double*p,const double*b,double*pred,double*err){
    Direct model;model.diagnostic=mask;model.n=n;model.nr=nr;model.a=obs;model.r=rv;model.cd=cd;model.tol=eps;model.rb.load(rot);
    std::atomic<int> next(0);
    auto work=[&](){
        for(;;){int i=next++;if(i>=nrow)return;
            model.run(p+30*i,b+11*i,pred+(n+nr)*i,err+4*i);
        }
    };
    std::vector<std::thread> pool;
    for(int i=1;i<threads;i++)pool.emplace_back(work);
    work();for(auto&worker:pool)worker.join();
}
extern "C" void trajectory(int nrow,int threads,int cd,int n,int nr,double eps,const double*rot,
    const double*obs,const double*rv,const double*p,const double*b,double*pred,double*err){
    trajectory_test(0,nrow,threads,cd,n,nr,eps,rot,obs,rv,p,b,pred,err);
}
