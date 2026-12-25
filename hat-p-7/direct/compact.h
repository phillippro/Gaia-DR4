#ifndef HP7_COMPACT_H
#define HP7_COMPACT_H
#include "model.h"
#include <float.h>
#include <inttypes.h>

// The same implementation used by tides_spin in the pinned REBOUNDx release.
extern V rebx_calculate_spin_orbit_accelerations(P*,P*,double,double,double,V);

typedef struct {
    Initial data;
    double yr,epsilon,Qp,first;
    int code,inside;
    V spin[2];
} Anchor;

static Anchor get_anchor(const char *name){
    FILE *fp=fopen(name,"r");
    REQUIRE(fp);
    Anchor a={0};
    Initial *d=&a.data;
    REQUIRE(fscanf(fp,"%d%d%lf%lf%lf%lf%lf%lf%d%d",&d->j,&d->n,&a.yr,&d->G,
                   &d->mean_motion,&a.epsilon,&a.Qp,&a.first,&a.code,&a.inside)==10);
    REQUIRE(d->n>=2 && d->n<=4 && a.code==0);
    for(int i=0;i<d->n;i++){
        P *p=d->init+i;
        REQUIRE(fscanf(fp,"%lf%lf%lf%lf%lf%lf%lf%lf",&p->m,&p->r,&p->x,&p->y,&p->z,&p->vx,&p->vy,&p->vz)==8);
    }
    for(int i=0;i<2;i++) REQUIRE(fscanf(fp,"%lf%lf%lf",&a.spin[i].x,&a.spin[i].y,&a.spin[i].z)==3);
    REQUIRE(fclose(fp)==0);
    return a;
}
typedef struct {
    double G, m[4], sum[4], mu[4], share[4], k2[2], I[2], sigma[2], td;
    double kR5[2],lag[2],ratio[2][4],torque[2][4];
    int n, gr;
    Sim *s;
} Params;
typedef struct {
    P jac[4];
    V spin[2],resid[2];
} Phase;
typedef struct {double inv2,shape,gravity,damping;} Pair;
typedef struct {
    V pos[4],mono[4],pert[4],newt[4];
    Pair tide[2][4];
    double potential[4],coefficient[4];
    // Pair displacements are from first to second body.
    V ac,bc,aB,bB,cB;
    double r2[4];
} Geometry;
typedef struct { V dv[4],dw[2]; } Rates;

static inline V loc(const P *p){return (V){p->x,p->y,p->z};}
static inline V vel(const P *p){return (V){p->vx,p->vy,p->vz};}
static inline V acc(const P *p){return (V){p->ax,p->ay,p->az};}
static inline void set_v(P *p,V v){p->vx=v.x;p->vy=v.y;p->vz=v.z;}
static inline void set_r(P *p,V v){p->x=v.x;p->y=v.y;p->z=v.z;}
static inline V blend(V a,V b,double f){return plus(a,times(diff(b,a),f));}
static inline V direction(V x,double G){double d2=norm2(x);return times(x,G/(d2*sqrt(d2)));}

static void setup(Sim *s,Physics *f,Params *p,Phase *y){
    *p=(Params){.G=s->G,.n=s->N,.gr=f->full,.s=s,.td=f->td};
    *y=(Phase){0};
    P *b=s->particles;
    for(int i=0;i<p->n;i++){
        p->m[i]=b[i].m;
        p->sum[i]=(i?p->sum[i-1]:0.)+b[i].m;
        p->mu[i]=p->G*p->sum[i];
        p->share[i]=p->m[i]/p->sum[i];
        y->jac[i].m=p->m[i];
        y->jac[i].r=b[i].r;
    }
    REQUIRE(p->gr==0 || p->gr==-1);
    for(int i=0;i<2;i++){
        p->k2[i]=*(double*)rebx_get_param(f->extras,b[i].ap,"k2");
        p->I[i]=f->inertia[i];
        p->sigma[i]=4.*f->lag[i]*s->G/(3.*pow(b[i].r,5.)*p->k2[i]);
        p->kR5[i]=p->k2[i]*pow(b[i].r,5.);
        p->lag[i]=f->lag[i];
        for(int k=0;k<p->n;k++) if(k!=i){
            p->ratio[i][k]=p->m[i]/(p->m[i]+p->m[k]);
            p->torque[i][k]=-p->m[k]*p->ratio[i][k]/p->I[i];
        }
        y->spin[i]=*f->spin[i];
    }
    // Build the first relative vector by explicit subtraction, avoiding roundoff in COM.
    V r={0},v={0};
    for(int i=1;i<p->n;i++){
        V x=diff(dr(b[i],b[0]),r),w=diff(dv(b[i],b[0]),v);
        set_r(&y->jac[i],x);set_v(&y->jac[i],w);
        r=plus(r,times(x,p->share[i]));v=plus(v,times(w,p->share[i]));
    }
}

// Reconstruct inertial coordinates with A initially at the origin.
// Recentre the whole system only when calling the stock diagnostic functions.
static void synchronize(const Params *p,const Phase *y,Physics *f){
    P *b=p->s->particles;
    V r={0},v={0};
    set_r(&b[0],r);set_v(&b[0],v);
    for(int i=1;i<p->n;i++){
        V x=loc(y->jac+i),w=vel(y->jac+i);
        set_r(&b[i],plus(r,x));set_v(&b[i],plus(v,w));
        r=plus(r,times(x,p->share[i])); v=plus(v,times(w,p->share[i]));
    }
    for(int i=0;i<2;i++) *f->spin[i]=y->spin[i];
    reb_simulation_move_to_com(p->s);
}

// Only positions enter these coefficients. Cache them for the midpoint iterations.
static inline Pair pair_geometry(const Params *p,int i,int j,double r2){
    const double inv=1./r2,ir3=inv*sqrt(inv);
    const double g=p->G*p->m[j]*ir3;
    const double shape=p->kR5[i]*inv*ir3/p->ratio[i][j];
    return (Pair){inv,shape,3.*g,-6.*p->lag[i]*g};
}
static inline void geometry(const Params *p,const Phase *y,Geometry *g){
    const int n=p->n;
    for(int i=1;i<n;i++){
        V r=g->pos[i]=loc(y->jac+i);
        double d2=g->r2[i]=norm2(r);
        double inv=1./sqrt(d2);
        g->potential[i]=p->mu[0]*inv;
        g->coefficient[i]=g->potential[i]/d2;
        g->mono[i]=times(r,-p->mu[i]*inv/d2);
        g->pert[i]=(V){0};
    }
    g->tide[0][1]=pair_geometry(p,0,1,g->r2[1]);
    g->tide[1][0]=pair_geometry(p,1,0,g->r2[1]);
    if(n>2){
        V x=g->pos[1],c=g->pos[2];
        g->ac=plus(c,times(x,p->share[1]));
        g->bc=diff(c,times(x,1.-p->share[1]));
        g->tide[0][2]=pair_geometry(p,0,2,norm2(g->ac));
        g->tide[1][2]=pair_geometry(p,1,2,norm2(g->bc));
        V u=direction(g->ac,p->G),v=direction(g->bc,p->G);
        g->pert[1]=times(diff(v,u),p->m[2]);
        g->pert[2]=diff(times(blend(u,v,p->share[1]),-p->sum[2]),g->mono[2]);
        if(n>3){
            V B=plus(g->pos[3],times(c,p->share[2]));
            g->aB=plus(B,times(x,p->share[1]));
            g->bB=diff(B,times(x,1.-p->share[1]));
            g->cB=diff(B,c);
            g->tide[0][3]=pair_geometry(p,0,3,norm2(g->aB));
            g->tide[1][3]=pair_geometry(p,1,3,norm2(g->bB));
            V U=direction(g->aB,p->G),W=direction(g->bB,p->G),Z=direction(g->cB,p->G);
            V mean=blend(U,W,p->share[1]);
            g->pert[1]=plus(g->pert[1],times(diff(W,U),p->m[3]));
            g->pert[2]=plus(g->pert[2],times(diff(Z,mean),p->m[3]));
            g->pert[3]=diff(times(blend(mean,Z,p->share[2]),-p->sum[3]),g->mono[3]);
        }
    }
    for(int i=1;i<n;i++) g->newt[i]=plus(g->mono[i],g->pert[i]);
}

// Jacobi form of the primary-source Hamiltonian correction in REBOUNDx gr.c.
// Convert coordinate to canonical velocity by a short fixed-point iteration.
static inline V pn(const Geometry *g,int i,V v){
    const double scale=1./(CSPEED*CSPEED);
    const double u=g->potential[i],k=g->coefficient[i];
    V w=v,x=g->pos[i];
    double a=(.5*norm2(v)+3.*u)*scale;
    for(int it=0;it<4;it++){
        w=times(v,1./(1.-a));
        const double anew=(.5*norm2(w)+3.*u)*scale;
        if(anew==a) break;
        a=anew;
    }
    double b=(u-1.5*norm2(w))*k*scale;
    double d=(dot(w,plus(g->newt[i],times(x,b)))-3.*k*dot(x,v))*scale;
    return diff(diff(times(x,b*(1.-a)),times(g->newt[i],a)),times(w,d));
}
static inline void tide_pair(const Params *p,const Phase *y,const Geometry *g,Rates *out,int i,int j,
                             V r,V v,V w){
    // r, v = source minus target. The reduced-mass torque is equal and opposite.
    const double q=p->ratio[i][j];
#ifdef HP7_REFERENCE_TIDE
    (void)g;
    P src={.m=p->m[i],.r=y->jac[i].r},dst={.m=p->m[j]};
    set_r(&src,r);set_v(&src,v);
    V L=rebx_calculate_spin_orbit_accelerations(&src,&dst,p->G,p->k2[i],p->sigma[i],w);
#else
    // Vector form of REBOUNDx 4.6.2 tides_spin. Expand (r x v) x r,
    // separate the radial component and factor out the common k2 (R/r)^5.
    (void)y;
    Pair t=g->tide[i][j];
    double h=dot(w,r);
    double radial=(2.5*h*h+2.*t.damping*dot(r,v))*t.inv2-.5*norm2(w)-t.gravity;
    V L=times(plus(diff(times(r,radial),times(w,h)),times(diff(v,cross(w,r)),t.damping)),t.shape);
#endif
    const double f=p->torque[i][j];
    out->dw[i]=plus(out->dw[i],times(cross(r,L),f));
    if(j<2) out->dv[1]=plus(out->dv[1],times(L,i?1.:-1.));
    else {
        const double t=p->m[j]/(p->m[i]+p->m[j]);
        out->dv[1]=plus(out->dv[1],times(L,i?t:-t));
        if(j==3) out->dv[2]=diff(out->dv[2],times(L,p->m[i]*t/p->sum[1]));
        out->dv[j]=diff(out->dv[j],times(L,q*p->sum[j]/p->sum[j-1]));
    }
}

static inline void rates(const Params *p,const Phase *y,const Geometry *g,
                         const V *v,const V *w,Rates *out){
    out->dw[0]=out->dw[1]=(V){0};
    for(int i=1;i<p->n;i++){
        out->dv[i]=g->pert[i];
        if(p->gr==0) out->dv[i]=plus(out->dv[i],pn(g,i,v[i]));
    }
    V x=g->pos[1],u=v[1];
    tide_pair(p,y,g,out,1,0,x,u,w[1]);
    tide_pair(p,y,g,out,0,1,times(x,-1.),times(u,-1.),w[0]);
    if(p->n>2){
        V va=times(u,-p->share[1]),vb=times(u,1.-p->share[1]);
        tide_pair(p,y,g,out,0,2,times(g->ac,-1.),diff(va,v[2]),w[0]);
        tide_pair(p,y,g,out,1,2,times(g->bc,-1.),diff(vb,v[2]),w[1]);
        if(p->n>3){
            V vB=plus(v[3],times(v[2],p->share[2]));
            tide_pair(p,y,g,out,0,3,times(g->aB,-1.),diff(va,vB),w[0]);
            tide_pair(p,y,g,out,1,3,times(g->bB,-1.),diff(vb,vB),w[1]);
        }
    }
}
static inline void drift(const Params *p,Phase *y,double dt){
    for(int i=1;i<p->n;i++) reb_whfast_kepler_solver(p->s,y->jac,p->mu[i],i,dt);
}

static inline int kick(const Params *p,Phase *y,const Geometry *g,double dt){
    V v0[4],v[4],w[2]={y->spin[0],y->spin[1]};
    for(int i=1;i<p->n;i++) v0[i]=v[i]=vel(y->jac+i);
    Rates k;
    int it;
    for(it=0;it<8;it++){
        rates(p,y,g,v,w,&k);
        int stable=1;
        for(int i=1;i<p->n;i++){
            V next=plus(v0[i],times(k.dv[i],.5*dt));
            if(it>0 && norm2(diff(next,v[i]))>1.e-28*norm2(v0[i])) stable=0;
            v[i]=next;
        }
        for(int i=0;i<2;i++){
            V next=plus(y->spin[i],times(k.dw[i],.5*dt));
            if(it>0 && norm2(diff(next,w[i]))>1.e-28*norm2(y->spin[i])) stable=0;
            w[i]=next;
        }
        if(it>0 && stable) break;
    }
    if(it==8) return 0;
    for(int i=1;i<p->n;i++) set_v(y->jac+i,plus(v0[i],times(k.dv[i],dt)));
    for(int i=0;i<2;i++){
        V delta=diff(times(k.dw[i],dt),y->resid[i]),next=plus(y->spin[i],delta);
        y->resid[i]=diff(diff(next,y->spin[i]),delta);
        y->spin[i]=next;
    }
    return it+1;
}

static inline Orbit elements(const Params *p,const Phase *y,int i){
    P primary={.m=p->sum[i-1]};
    return reb_orbit_from_particle(p->G,y->jac[i],primary);
}
#endif
