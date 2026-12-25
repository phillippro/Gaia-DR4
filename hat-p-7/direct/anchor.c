// Export a consistent saved state from the same C ABI as the original campaign.
// No access to output files from the continuation code and no edits to the IAS15 run.
#define main direct_entry_point
#include "direct.c"
#undef main

int main(int argc,char **argv){
    REQUIRE(argc==4);
    const int j=atoi(argv[1]);
    init=read_initial(j);
    REQUIRE(snprintf(dir,sizeof(dir),"%s/%03d",argv[2],j)<(int)sizeof(dir));
    FILE *fp=open_in("resume.bin","rb");
    REQUIRE(fread(&z,sizeof(z),1,fp)==1 && fclose(fp)==0);
    REQUIRE(z.j==j && z.magic==magic && z.gr==0);
    char buf[800];path(buf,z.snapshots%2?"a.bin":"b.bin");
    Sim *s=reb_simulation_create_from_file(buf,-1);
    REQUIRE(s && s->N==(unsigned)init.n && s->t==z.t && s->steps_done==z.steps && s->G==init.G);
    for(int i=0;i<init.n;i++) REQUIRE(s->particles[i].m==init.init[i].m && s->particles[i].r==init.init[i].r);
    FILE *out=fopen(argv[3],"wx");
    REQUIRE(out);
    fprintf(out,"%d %d %.17g %.17g %.17g %.17g %.17g %.17g %d %d\n",j,init.n,z.t,init.G,
            init.mean_motion,z.eps,z.Qp,z.times[HJ],z.code,z.inside);
    for(int i=0;i<init.n;i++){
        P p=s->particles[i];
        fprintf(out,"%.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g\n",
            p.m,p.r,p.x,p.y,p.z,p.vx,p.vy,p.vz);
    }
    for(int i=0;i<2;i++){
        V w=z.spin[i];
        fprintf(out,"%.17g %.17g %.17g\n",w.x,w.y,w.z);
    }
    REQUIRE(!ferror(out) && fclose(out)==0);
    printf("%s t=%.12g elapsed=%.6f inside=%d a=%.8g e=%.8g\n",argv[3],s->t,s->t-z.times[HJ],z.inside,orbit_b(s).a,orbit_b(s).e);
    return 0;
}
