// Evaluate both hosts at every requested period using a single refitted null
// per data set. Reuse the measured-model data structures and both starts.
#include "../joint.cpp"

extern "C" int exact_spectrum(int n,int ng,const double *in,int drift,int shared,double rho,
                              int count,const double *obs,const double *starts,
                              int nf,const double *periods,const double *base,
                              double *scores,double *diagnostics,int *failure) {
    using namespace dual;
    int draw=0,k=0;
    try {
        Model d(n,ng,in,drift,shared,rho);
        if(nf<1) throw std::runtime_error("No frequencies");
        auto other=load(starts+WIDTH);
        std::vector<Wave> waves(2*nf);
        for(k=0;k<nf;k++) for(int h=0;h<2;h++)
            d.all.wave(h,periods[k],waves[2*k+h]);
        for(draw=0;draw<count;draw++,obs+=n,base+=WIDTH,diagnostics+=3) {
            Scratch w;
            State null=load(base);
            predict(d,null,obs,nullptr,w.w);
            null.ll=likelihood(d,null,w);
            if(std::abs(null.ll-base[31])>2.e-7) throw std::runtime_error("Incorrect null");
            double better=0.,maxgain=0.,maxit=0.;
            for(k=0;k<2*nf;k++) {
                auto a=fit(d,null,obs,&waves[k],w);
                auto b=fit(d,other,obs,&waves[k],w);
                const double delta=2.*(std::max(a.ll,b.ll)-null.ll);
                if(!(delta>=-1.e-7 && std::isfinite(delta))) throw std::runtime_error("Non-nested test");
                *(scores++)=delta;
                double gain=2.*(b.ll-a.ll);
                if(gain>.01) better++;
                maxgain=std::max(maxgain,gain);
                maxit=std::max(maxit,double(std::max(a.nit,b.nit)));
            }
            diagnostics[0]=better;
            diagnostics[1]=maxgain;
            diagnostics[2]=maxit;
        }
        return 0;
    } catch(const std::exception &e) {
        failure[0]=draw; failure[1]=k;
        std::fprintf(stderr,"spectrum row %d wave %d: %s\n",draw,k,e.what());
        return 1;
    }
}
