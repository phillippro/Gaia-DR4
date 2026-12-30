// Gl 229 only. A proposed circumbinary orbit changes the ten relative
// observations but neither stellar velocity nor the absolute data. The
// proposal uses the survey photocentre covariance. The full image model
// and dynamical likelihood replace it with an exact density correction.
#ifndef BD_MORE
#error "requires full image covariance"
#endif
#include "orbit.cpp"

extern "C" void gl_proposal(const Proposal *p,int count,int columns,int end,
  const char *host,const double *samp,const double *extra,double scale,double *out){
    const Data *d=p->d;
    assert(!d->known && d->ni==10 && d->dim==9 && d->mode==0 && !d->extended_cov.empty());
    assert((!host[0] && end==9) || (host[0]=='A' && !host[1] && end==16));
    assert(d->hill_fraction==0.);
    for(int i=0;i<count;i++){
        const double *v=samp+columns*i,*s=v+end;
        double x[32],z[N],*r=out+3*i;
        r[0]=INVALID; r[1]=r[2]=0.;
        double jac=p->apply(v,host,s,x,scale);
        if(jac<=INVALID)continue;
        double logp=d->predict(x,host,z,nullptr);
        if(logp<=INVALID)continue;
        double a,b,c;
        double ii=d->image(z,s,a),al=d->scan(z+20,s,b),rv=d->radial(z+20+d->ng+d->nh,s,c);
        double L=logp-.5*(ii+al+rv+a+b+c)+jac;
        if(!std::isfinite(L))continue;
        double old=-.5*(ii+a);
        Inner sat;sat.init(extra+7*i,false,x[6],x[7],x[8]);
        for(int j=0;j<d->ni;j++){
            assert(d->im[j].body);
            double u,w,vel;sat.get(d->im[j].t-d->ref,u,w,vel);
            z[2*j]+=u;z[2*j+1]+=w;
        }
        double det=0.,chi=d->image(z,s,det);
        r[0]=L;r[1]=-.5*(chi+det)-old;r[2]=x[7]-sat.m;
    }
}

