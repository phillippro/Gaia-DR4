// Additional compact circular orbit at the common dynamical epoch.
// Initial state layout is [mass,x,y,z,vx,vy,vz] for A, planet, B1 and B2.
// x = host (1 or 2), trial mass in M_Jup, period in dynamical days,
// unit separation and perpendicular unit velocity in the A inertial frame.
static int split_subsystem(double *state,int& n,const double*x,double*diag){
    using namespace hier;
    if(n!=4||(x[0]!=1. && x[0]!=2.)||x[1]<0.||x[2]<=0.)return -1;
    const int h=1+int(x[0]);
    double *primary=state+7*h,*sat=state+7*n;
    const double total=primary[0],m=x[1]/MJ,frac=m/total;
    if(!(total>0.&&m<total))return -1;
    Vec e{x[3],x[4],x[5]},u{x[6],x[7],x[8]};
    if(std::abs(e.len()-1.)>1.e-10||std::abs(u.len()-1.)>1.e-10||std::abs(e.dot(u))>1.e-10)return -1;
    const double a=std::cbrt(total*sq(x[2]/YR)),speed=std::sqrt(GM*total/a);
    double d[6];
    (e*a).write(d);
    (u*speed).write(d+3);
    primary[0]=total-m;sat[0]=m;
    std::fill_n(diag,12,0.);
    diag[0]=std::abs(primary[0]+sat[0]-total);
    for(int i=0;i<6;i++){
        double before=primary[1+i];
        primary[1+i]=before-frac*d[i];
        sat[1+i]=before+(1.-frac)*d[i];
        double bary=(primary[0]*primary[1+i]+sat[0]*sat[1+i])/total;
        int k=(i<3)?1:2;
        diag[k]=std::max(diag[k],std::abs(bary-before));
        diag[k+2]=std::max(diag[k+2],std::abs(sat[1+i]-primary[1+i]-d[i]));
    }
    diag[5]=a;diag[6]=1.;diag[7]=1.;diag[8]=.5;
    n+=1;
    return h;
}
