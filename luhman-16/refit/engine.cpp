#include "core.hpp"
#include <cstdio>
#include <exception>

// Small C interface used by the independent Python checks and by the
// simulation runner. All strides are counts of float64 numbers.
namespace l16 {
constexpr int WIDTH=MAX_P+NV+3;
State load(const double *in) {
    State st;
    std::copy_n(in,MAX_P,st.p.begin());
    std::copy_n(in+MAX_P,NV,st.var.begin());
    return st;
}
void save(const State &st, double *out) {
    std::copy_n(st.p.begin(),MAX_P,out);
    std::copy_n(st.var.begin(),NV,out+MAX_P);
    out[MAX_P+NV]=st.ll;
    out[MAX_P+NV+1]=st.iterations;
    out[MAX_P+NV+2]=st.status;
}
}
#define HANDLE_ERRORS catch (const std::exception &exc) { \
    std::fprintf(stderr,"luhman16: %s\n",exc.what()); return 1; }
extern "C" int single(int n, const double *input, int drift, int independent,
                      double *state, const double *y, int host, double period,
                      int optimise, double *diagnostics, double tol) {
    using namespace l16;
    try {
        Data data(n,input,drift,independent);
        Work w;
        Wave signal;
        if (host>=0) data.wave(host,period,signal);
        const Wave *wave=host<0 ? nullptr : &signal;
        State st=load(state);
        if (independent) st.var[3]=0.;
        if (optimise) st=fit(data,st,y,wave,w,2000,tol);
        else {
            predict(data,st,y,wave,w);
            st.ll=likelihood(data,st,w);
        }
        save(st,state);
        int count=data.base+(wave?4:0);
        for (int i=0; i<n; ++i) {
            *diagnostics++=w.residual[i]; *diagnostics++=w.diag[i];
            *diagnostics++=w.off[i]; *diagnostics++=w.good[i];
            std::copy_n(w.J[i].begin(),count,diagnostics);
            diagnostics+=count;
        }
        std::copy_n(w.score.begin(),NV,diagnostics);
        return 0;
    } HANDLE_ERRORS
}

#include "scan.hpp"
extern "C" int search(int n, const double *input, int drift, int independent,
                      const double *state, const double *alt_start, int count, const double *y,
                      int over, int keep, int ntarget, const double *targets,
                      double *out, double *screen, int nscreen, double *restarts) {
    using namespace l16;
    try {
        Data data(n,input,drift,independent);
        Bank bank(data,over);
        if (nscreen && nscreen!=bank.size) throw std::runtime_error("screen size");
        for (int draw=0; draw<count; ++draw,y+=n) {
            Work w;
            Wave signal;
            int slow=0, maxit=0;
            // Narrow and inflated-noise starts prevent an entire instrument
            // being stuck in the outlier class for a strong injected signal.
            // Both starts use only the observed binary fits, never the injected
            // orbit, period, noise draw or true mass.
            auto twice = [&](const State &warm, const Wave *sig, int index) {
                Work other;
                State a=checked(data,warm,y,sig,w,slow);
                State b=checked(data,load(alt_start),y,sig,other,slow);
                maxit=std::max(maxit,std::max(a.iterations,b.iterations));
                restarts[index]=2*(b.ll-a.ll);
                if (b.ll>a.ll) {
                    if (!sig) {
                        predict(data,b,y,nullptr,w);
                        b.ll=likelihood(data,b,w);
                    }
                    return b;
                }
                return a;
            };
            const State null=twice(load(state),nullptr,0);
            const auto peaks=bank.peaks(w,keep,nscreen?screen+draw*2*nscreen:nullptr);
            State best;
            double *trials=out+4+(2+ntarget)*WIDTH;
            int nrank[2]={};
            for (const auto &c:peaks) {
                data.wave(c.h,1./c.freq,signal);
                int rank=nrank[c.h]++;
                State alt=twice(null,&signal,1+c.h*keep+rank);
                if (alt.ll+1.e-8<null.ll) throw std::runtime_error("non-nested likelihood");
                double *t=trials+4*(c.h*keep+rank);
                t[0]=1./c.freq; t[1]=c.score; t[2]=2*(alt.ll-null.ll); t[3]=c.k;
                if (alt.ll>best.ll) {
                    best=alt;
                    out[0]=c.h; out[1]=rank;
                }
            }
            if (!nrank[0] || !nrank[1]) throw std::runtime_error("no peaks");
            save(null,out+4); save(best,out+4+WIDTH);
            // The fixed-period tests are deliberately downstream of the
            // blind winner. They cannot enter the peak list.
            for (int t=0; t<ntarget; ++t) {
                data.wave(int(targets[2*t]),targets[2*t+1],signal);
                State alt=twice(null,&signal,1+2*keep+t);
                if (alt.ll+1.e-8<null.ll) throw std::runtime_error("non-nested target");
                save(alt,out+4+(2+t)*WIDTH);
            }
            out[2]=slow; out[3]=maxit;
            out=trials+8*keep;
            restarts+=1+2*keep+ntarget;
        }
        return 0;
    } HANDLE_ERRORS
}
