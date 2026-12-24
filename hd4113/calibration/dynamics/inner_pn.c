// Isolated inner-pair 1PN relative acceleration, harmonic coordinates.
// See arXiv:2004.09390, Eq. 8. AU, Julian year and solar mass units.
// Distribute over A and b so no spurious inner centre-of-mass force appears.
#include "rebound.h"
#include <math.h>
void pn(struct reb_simulation *sim){
    struct reb_particle *a=&sim->particles[0], *b=&sim->particles[1];
    const double c=299792458./4740.470463533348;
    const double m=a->m+b->m, eta=(a->m/m)*(b->m/m), mu=sim->G*m;
    const double x=b->x-a->x,y=b->y-a->y,z=b->z-a->z;
    const double u=b->vx-a->vx,v=b->vy-a->vy,w=b->vz-a->vz;
    const double r=sqrt(x*x+y*y+z*z), dr=(x*u+y*v+z*w)/r;
    const double scale=mu/(r*r*c*c);
    const double R=scale*((4+2*eta)*mu/r-(1+3*eta)*(u*u+v*v+w*w)+1.5*eta*dr*dr)/r;
    const double V=scale*(4-2*eta)*dr;
    const double dx=R*x+V*u,dy=R*y+V*v,dz=R*z+V*w;
    a->ax-=dx*b->m/m; a->ay-=dy*b->m/m; a->az-=dz*b->m/m;
    b->ax+=dx*a->m/m; b->ay+=dy*a->m/m; b->az+=dz*a->m/m;
}
void installpn(struct reb_simulation *sim){
    sim->force_is_velocity_dependent=1;
    sim->additional_forces=pn;
}
