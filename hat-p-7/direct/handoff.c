// Transfer an accepted split checkpoint back to a portable IAS15 starting state.
#define main split_entry_point
#include "compact.c"
#undef main
int main(int argc,char **argv){
    REQUIRE(argc==4);
    Anchor a=get_anchor(argv[1]);
    FILE *fp=fopen(argv[2],"rb");REQUIRE(fp);
    Progress x;
    REQUIRE(fread(&x,sizeof(x),1,fp)==1 && !fclose(fp));
    REQUIRE(x.j==a.data.j && x.magic==identity && x.start==a.yr && x.t>=x.start && x.first==a.first);
    Sim *s=create_sim(&a.data);
    Physics f=attach_model(s,a.data.mean_motion,a.epsilon,a.Qp,0,a.spin);
    Params p;
    Phase y;
    setup(s,&f,&p,&y);
    REQUIRE(x.lag_b==f.lag[1]);
    synchronize(&p,&x.y,&f);
    Orbit b=orbit_b(s),reference=elements(&p,&x.y,1);
    REQUIRE(fabs(b.e-reference.e)<1.e-9 && fabs(b.a-reference.a)<1.e-10);
    int inside=b.a>0 && b.a<.1 && b.e<.1;
    FILE *out=fopen(argv[3],"wx");
    REQUIRE(out);
    fprintf(out,"%d %d %.17g %.17g %.17g %.17g %.17g %.17g %d %d\n",
        a.data.j,a.data.n,x.t,s->G,a.data.mean_motion,a.epsilon,a.Qp,a.first,0,inside);
    for(int i=0;i<a.data.n;i++){
        P bdy=s->particles[i];
        fprintf(out,"%.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g\n",
            bdy.m,bdy.r,bdy.x,bdy.y,bdy.z,bdy.vx,bdy.vy,bdy.vz);
    }
    for(int i=0;i<2;i++) fprintf(out,"%.17g %.17g %.17g\n",x.y.spin[i].x,x.y.spin[i].y,x.y.spin[i].z);
    REQUIRE(!ferror(out) && !fclose(out));
    printf("handoff j=%03d n=%d t=%.15g a=%.10g e=%.10g psi=%.10g\n",
           x.j,x.resolution,x.t,b.a,b.e,angle(b.hvec,x.y.spin[0]));
    return 0;
}
