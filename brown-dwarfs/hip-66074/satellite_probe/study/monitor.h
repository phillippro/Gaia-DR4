/* Instantaneous osculating diagnostics at the requested events. These do
   not test stability between events or outside the observed interval. */
static int observe_orbit(const struct reb_simulation*sim,int host,double*diag){
    const struct reb_particle h=sim->particles[host], s=sim->particles[4];
    const struct reb_particle other=sim->particles[5-host];
    const double total=h.m+s.m, mu=sim->G*total, f=s.m/total;
    const double x=s.x-h.x,y=s.y-h.y,z=s.z-h.z;
    const double vx=s.vx-h.vx,vy=s.vy-h.vy,vz=s.vz-h.vz;
    const double r=sqrt(x*x+y*y+z*z),v2=vx*vx+vy*vy+vz*vz,rv=x*vx+y*vy+z*vz;
    const double dx=h.x+f*x-other.x,dy=h.y+f*y-other.y,dz=h.z+f*z-other.z;
    const double sep=sqrt(dx*dx+dy*dy+dz*dz);
    const double u=.5*v2*r/mu;
    const double l2=r*r*v2-rv*rv;
    const double e=sqrt(fmax(0.,1.+(v2-2.*mu/r)*l2/(mu*mu)));
    if(!isfinite(r+u+e+sep)||r<=0.||sep<=0.)return -1;
    diag[6]=fmin(diag[6],r/diag[5]);
    diag[7]=fmax(diag[7],r/diag[5]);
    diag[8]=fmax(diag[8],u);
    diag[9]=fmax(diag[9],e);
    diag[10]=fmax(diag[10],r/sep);
    diag[11]+=1.;
    return 0;
}
