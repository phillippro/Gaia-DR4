#ifndef HP7_REP_INPUT_H
#define HP7_REP_INPUT_H
#include "model.h"

// Only the input file and ID convention change in the independent Monte Carlo set.
static Initial rep_read(int j){
    Initial d={0};
    FILE *fp=fopen("inputs/rep_states.txt","r");
    REQUIRE(fp && j>=0 && j<192);
    char line[4096];
    for(int i=0;i<j;i++) REQUIRE(fgets(line,sizeof(line),fp));
    REQUIRE(fscanf(fp,"%d%d%d%d%d%lf%lf%lf%d",&d.j,&d.id,&d.phase,&d.wide,
        &d.source,&d.q0,&d.G,&d.mean_motion,&d.n)==9);
    REQUIRE(d.j==j && d.id==1000+j/2 && d.phase==0 && d.wide==j%2 && d.n==3+j%2);
    for(int i=0;i<d.n;i++){
        P *p=d.init+i;
        REQUIRE(fscanf(fp,"%lf%lf%lf%lf%lf%lf%lf%lf",&p->m,&p->r,&p->x,&p->y,&p->z,&p->vx,&p->vy,&p->vz)==8);
    }
    REQUIRE(fclose(fp)==0);
    return d;
}
#define read_initial rep_read
#endif
