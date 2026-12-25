#ifndef HP7_ALLMASS_H
#define HP7_ALLMASS_H
// All-body 1PN supplement. Equations as in Newhall et al. (1983) and
// REBOUNDx 4.6.2 gr_full.c (Shi, Rein & Tamayo, GPL v3 or later).
// Keep the same inertial barycentric velocity convention and solve the
// acceleration-dependent terms. Cache only quantities fixed during a kick.
typedef struct {
    V r;                    // position of i relative to j
    double inv2, force, potential;   // r^-2, G m_j/(r^3 c^2), G m_j/(r c^2)
} Source;
typedef struct {
    Source pair[4][4];
    V fixed[4];
} Field;

static inline void build_field(Field *f,const Params *p,const Phase *y){
    const int n=p->n;
    const double c2=CSPEED*CSPEED;
    V r[4]={{0}},newton[4]={{0}},center={0};
    double potential[4]={0};
    for(int i=1;i<n;i++){
        V u={y->jac[i].x,y->jac[i].y,y->jac[i].z};
        r[i]=plus(u,center);
        center=plus(center,times(u,p->share[i]));
    }
    for(int i=0;i<n;i++) for(int j=i+1;j<n;j++){
        V x=diff(r[i],r[j]);
        double d2=norm2(x),inv2=1./d2,gm=p->G*sqrt(inv2);
        double u=gm*p->m[j],v=gm*p->m[i];
        potential[i]+=u;potential[j]+=v;
        newton[i]=diff(newton[i],times(x,u*inv2));
        newton[j]=plus(newton[j],times(x,v*inv2));
        f->pair[i][j]=(Source){x,inv2,u*inv2/c2,u/c2};
        f->pair[j][i]=(Source){times(x,-1.),inv2,v*inv2/c2,v/c2};
    }
    for(int i=0;i<n;i++){
        V a={0};
        for(int j=0;j<n;j++) if(i!=j){
            const Source *s=&f->pair[i][j];
            double w=4.*potential[i]+potential[j]+.5*dot(s->r,newton[j]);
            a=plus(plus(a,times(s->r,s->force*w)),times(newton[j],3.5*s->potential));
        }
        f->fixed[i]=a;
    }
}

static inline void add_allmass(const Field *f,const Params *p,const V *jac,V *dvout){
    const int n=p->n;
    V v[4]={{0}},center={0},rhs[4],a[4];
    double speed2[4];
    for(int i=1;i<n;i++){
        v[i]=plus(jac[i],center);
        center=plus(center,times(jac[i],p->share[i]));
    }
    for(int i=0;i<n;i++){
        v[i]=diff(v[i],center);
        speed2[i]=norm2(v[i]);
    }
    for(int i=0;i<n;i++){
        V t=f->fixed[i];
        for(int j=0;j<n;j++) if(i!=j){
            const Source *s=&f->pair[i][j];
            const double h=dot(s->r,v[j]);
            const double A=4.*dot(v[i],v[j])-speed2[i]-2.*speed2[j]+1.5*h*h*s->inv2;
            const double B=4.*dot(s->r,v[i])-3.*h;
            t=plus(t,times(plus(times(s->r,A),times(diff(v[i],v[j]),B)),s->force));
        }
        rhs[i]=a[i]=t;
    }
    // In the guarded regime |Gm/(r c^2)| is of order 1e-6 or less.
    // Three substitutions leave corrections well below roundoff in the kick.
    for(int k=0;k<3;k++) for(int i=0;i<n;i++){
        V r=rhs[i];
        for(int j=0;j<n;j++) if(i!=j){
            const Source *s=&f->pair[i][j];
            r=plus(plus(r,times(s->r,.5*s->force*dot(s->r,a[j]))),times(a[j],3.5*s->potential));
        }
        a[i]=r;
    }
    V mean=a[0];
    for(int i=1;i<n;i++){
        V relative=diff(a[i],mean);
        dvout[i]=plus(dvout[i],relative);
        mean=plus(mean,times(relative,p->share[i]));
    }
}
#endif
