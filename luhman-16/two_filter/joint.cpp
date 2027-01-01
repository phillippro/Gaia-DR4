#include "search.hpp"
#include <cstdio>
#include <memory>

namespace dual {
State load(const double *v) {
    State s;
    std::copy_n(v,21,s.p.begin());
    std::copy_n(v+21,4,s.amp.begin());
    std::copy_n(v+25,6,s.var.begin());
    return s;
}
void save(const State &s,double *v,double improvement=0.) {
    std::copy_n(s.p.begin(),21,v);
    std::copy_n(s.amp.begin(),4,v+21);
    std::copy_n(s.var.begin(),6,v+25);
    v[31]=s.ll; v[32]=s.nit; v[33]=improvement;
}
}
#define CATCH_ERROR catch(const std::exception &e) { \
    std::fprintf(stderr,"two-filter fit: %s\n",e.what()); return 1; }

// Diagnostics: residual, diagonal, cross-filter or paired-Gaia precision,
// P(inlier), mean derivatives, followed by the variance score vector.
extern "C" int evaluate(int n,int ng,const double *in,int drift,int shared,double rho,
                        const double *y,double *state,const double *x,int has_signal,
                        double tolerance,double *out) {
    using namespace dual;
    try {
        Model d(n,ng,in,drift,shared,rho);
        State s=load(state);
        if (!shared) s.var[5]=0.;
        Scratch w;
        Wave signal;
        if(has_signal) for(int i=0;i<n;++i) std::copy_n(x+4*i,4,signal[i].begin());
        const Wave *wave=has_signal?&signal:nullptr;
        if(tolerance>0) s=fit(d,s,y,wave,w,tolerance);
        else { predict(d,s,y,wave,w.w);s.ll=likelihood(d,s,w); }
        save(s,state);
        for(int i=0;i<n;++i) {
            *out++=w.w.residual[i]; *out++=w.w.diag[i]; *out++=w.w.off[i];
            *out++=w.w.good[i];
            std::copy_n(w.w.J[i].begin(),d.np,out);
            out+=d.np;
        }
        *out++=w.w.score[0]; *out++=w.w.score[1]; *out++=w.w.score[3];
        for(int k=0;k<3;++k) *out++=w.hscore[k];
        return 0;
    } CATCH_ERROR
}

// One null, both exact-period alternatives and the best blind state. The
// exact-period statistics are evaluated only after locking in the blind result.
extern "C" int survey(int n,int ng,const double *in,int drift,int shared,double rho,
                      int count,const double *obs,const double *starts,int keep,
                      double target,double *states,double *peaks,double *audit,
                      int nscore,double *scores,int *failure) {
    using namespace dual;
    int draw=0;
    try {
        Model d(n,ng,in,drift,shared,rho);
        std::unique_ptr<l16::Bank> bank;
        if(keep) bank.reset(new l16::Bank(d.all,5));
        if(nscore && (!keep || bank->size!=nscore)) throw std::runtime_error("screen dimensions");
        const State initial=load(starts), other=load(starts+WIDTH);
        Wave target_wave[2];
        for(int h=0;h<2;++h) d.all.wave(h,target,target_wave[h]);
        for(;draw<count;++draw,obs+=n,states+=4*WIDTH,peaks+=8*keep,audit+=5) {
            Scratch w, extra;
            int maximum=0,improved=0;
            double better=0.;
            auto twice = [&](const State &warm,const Wave *x,double *out) {
                State a=fit(d,warm,obs,x,w);
                State b=fit(d,other,obs,x,extra);
                double diff=2*(b.ll-a.ll);
                maximum=std::max({maximum,a.nit,b.nit});
                if(diff>.01) ++improved;
                if(diff>0) {
                    a=b;
                    if (!x) {
                        predict(d,a,obs,x,w.w);
                        a.ll=likelihood(d,a,w);
                    }
                }
                if(out) save(a,out,diff);
                better=diff;
                return a;
            };
            const State null=twice(initial,nullptr,states);
            int actual=0;
            if(keep) {
                std::vector<double> scr(2*bank->size);
                if(d.np==17) screen<17>(d,*bank,w.w,scr.data());
                else screen<21>(d,*bank,w.w,scr.data());
                if(nscore) std::copy(scr.begin(),scr.end(),scores+draw*2*nscore);
                State best;
                double gain=0.;
                for(int h=0;h<2;++h) {
                    auto peaks_h=maxima(*bank,scr.data(),h);
                    int length=std::min(keep,int(peaks_h.size()));
                    if(!length) throw std::runtime_error("no local peak");
                    for(int k=0;k<length;++k) {
                        const auto &p=peaks_h[k];
                        Wave x;
                        d.all.wave(h,1./p.freq,x);
                        State s=twice(null,&x,nullptr);
                        if(s.ll<null.ll-1.e-7) throw std::runtime_error("non-nested peak");
                        auto v=peaks+(h*keep+k)*4;
                        v[0]=1./p.freq; v[1]=p.score; v[2]=2*(s.ll-null.ll); v[3]=better;
                        ++actual;
                        if(s.ll>best.ll) {
                            best=s; gain=better;
                            audit[0]=h; audit[1]=k;
                        }
                    }
                }
                save(best,states+3*WIDTH,gain);
            }
            for(int h=0;h<2;++h) {
                State s=twice(null,&target_wave[h],states+(1+h)*WIDTH);
                if(s.ll<null.ll-1.e-7) throw std::runtime_error("non-nested fixed test");
            }
            audit[2]=maximum; audit[3]=improved; audit[4]=actual;
        }
        return 0;
    } catch(const std::exception &e) {
        *failure=draw;
        std::fprintf(stderr,"survey row %d: %s\n",draw,e.what());
        return 1;
    }
}
