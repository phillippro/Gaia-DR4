// Called only in Series::eval under CD_ALTERNATES. Angular reflexes are
// computed consistently with rvpost.motion, sharing a common pole in
// the two-signal case. The second signal is a circular Kepler component.
const int kind=int(u[35]);
const bool dual=kind==3||kind==4;
const bool mass=kind==5;
const bool ecc=kind==2||kind==4||mass;
assert(!nov && kind>=1 && kind<=5);
pb=mass?RVControl::period(u[11],flag,logj):150.*std::pow(4./3.,u[11]);
eb=ecc?.6*u[12]:0.;
r0=ecc?TWOPI*u[13]:0.;
pin=dual?60.*std::pow(2.,u[37]):0.;
double z=pb*86400./(TWOPI*AU)*std::sqrt(1.-eb*eb);
double a=std::cbrt(mb/MJ*sq(pb/YR));
double zz=pin*86400./(TWOPI*AU);
double aa=dual?std::cbrt(mb/MJ*sq(pin/YR)):1.;
ob=TWOPI*u[17];
double design[4][cap]{};
for(int i=0;i<nb;i++){
    double x,y;
    solve(TWOPI*(b[i].t-base)/pb+r0,eb,0.,y,x);
    double den=1.-eb*x;
    design[0][i]=250.*(1.-eb*eb)*x/den;
    design[1][i]=250.*std::sqrt(1.-eb*eb)*y/den;
    if(dual){
        double psi=TWOPI*(b[i].t-base)/pin;
        design[2][i]=120.*std::cos(psi);
        design[3][i]=120.*std::sin(psi);
    }
}
if(mass){
    // Log-uniform m_sat / (m_sat + m_primary) over 0.001 ... 1/11.
    q=.001*std::pow(1000./11.,u[14]);
    ci=2.*u[16]-1.;
    double si=std::sqrt(1.-ci*ci);
    rscale=z/si;kl=a*q/rscale;
    g0=kl*std::cos(TWOPI*u[15]);g1=kl*std::sin(TWOPI*u[15]);
    for(int i=0;i<nb;i++){
        vB[i]=(g0*design[0][i]+g1*design[1][i])/250.;
        vold[i]=original[i]-vB[i];
    }
    lbc=extra.profile(b,nb,jb,vold);
}else{
    // Conditional draw using the whitened visit vector and all columns
    // simultaneously. Unit-normal priors act on the scaled amplitudes.
    const int nc=dual?4:2;
    double W[4][cap],wh[cap],L[4][4]{},m[4]{},c[4]={u[14],u[15],u[38],u[39]};
    extra.remove(nb,original,wh);
    double chi=0.,ld=extra.logdet;
    for(int i=0;i<nb;i++)chi+=sq(wh[i]);
    for(int j=0;j<nc;j++){
        extra.remove(nb,design[j],W[j]);
        for(int i=0;i<nb;i++)m[j]+=W[j][i]*wh[i];
        for(int k=0;k<=j;k++){
            double v=double(j==k);
            for(int i=0;i<nb;i++)v+=W[j][i]*W[k][i];
            for(int i=0;i<k;i++)v-=L[j][i]*L[k][i];
            if(k==j){
                L[j][j]=std::sqrt(v);ld+=std::log(v);
                m[j]/=L[j][j];chi-=sq(m[j]);
            }else{
                L[j][k]=v/L[k][k];m[j]-=L[j][k]*m[k];
            }
        }
    }
    for(int j=nc-1;j>=0;j--){
        c[j]+=m[j];
        for(int k=j+1;k<nc;k++)c[j]-=L[k][j]*c[k];
        c[j]/=L[j][j];
        for(int i=0;i<nb;i++)vB[i]+=c[j]*design[j][i];
    }
    lbc=-.5*(chi+ld+(nb-1)*std::log(TWOPI));
    g0=250.*c[0];g1=250.*c[1];kl=std::hypot(g0,g1);
    if(dual){gin=120.*c[2];hin=120.*c[3];kin=std::hypot(gin,hin);}
    double minfrac=kl*z/a+kin*zz/aa;
    if(minfrac>=1./11.)return INVALID;
    const double span=std::sqrt(1.-sq(11.*minfrac));
    ci=span*(2.*u[16]-1.);
    logj+=std::log(span/u[36]);
    rscale=z/std::sqrt(1.-ci*ci);inner_scale=zz/std::sqrt(1.-ci*ci);
    q=rscale*kl/a;qin=inner_scale*kin/aa;
}
