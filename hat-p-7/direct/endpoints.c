// Export only the final accepted IAS15 Cartesian states and the two spins.
// Uses the writer's ABI. No force evaluation, integration or output-tree edits.
#define main direct_entry_point
#include "direct.c"
#undef main

int main(int argc, char **argv){
    REQUIRE(argc>1);
    puts("group\tj\tyr\tsteps\tstate\tgr\tG\tbody\tm\tr\tx\ty\tz\tvx\tvy\tvz\twx\twy\twz");
    for(int g=1;g<argc;g++){
        const char *group=argv[g];
        REQUIRE(strlen(group)>0 && strspn(group,"abcdefghijklmnopqrstuvwxyz0123456789")==strlen(group));
        int found=0;
        for(int j=0;j<192;j++){
            REQUIRE(snprintf(dir,sizeof(dir),"runs/%s/%03d",group,j)<(int)sizeof(dir));
            char buf[800];
            path(buf,"resume.bin");
            FILE *fp=fopen(buf,"rb");
            if(!fp && errno==ENOENT) continue;
            REQUIRE(fp && fread(&z,sizeof(z),1,fp)==1 && fgetc(fp)==EOF && !ferror(fp) && fclose(fp)==0);
            REQUIRE(z.magic==magic && z.j==j && z.snapshots>0 && z.code>=ACTIVE && z.code<=IMPACT_A);
            path(buf,z.snapshots%2?"a.bin":"b.bin");
            Sim *s=reb_simulation_create_from_file(buf,-1);
            REQUIRE(s && s->N==(unsigned)(3+j%2) && s->t==z.t && s->steps_done==z.steps);
            for(unsigned i=0;i<s->N;i++){
                const P p=s->particles[i];
                const V w=i<2?z.spin[i]:(V){0.,0.,0.};
                printf("%s\t%d\t%.17g\t%" PRIu64 "\t%s\t%d\t%.17g\t%u",group,j,s->t,
                       z.steps,names[z.code],z.gr,s->G,i);
                printf("\t%.17g\t%.17g\t%.17g\t%.17g\t%.17g\t%.17g\t%.17g\t%.17g",
                       p.m,p.r,p.x,p.y,p.z,p.vx,p.vy,p.vz);
                printf("\t%.17g\t%.17g\t%.17g\n",w.x,w.y,w.z);
            }
            reb_simulation_free(s);
            found++;
        }
        REQUIRE(found>0);
    }
    REQUIRE(!ferror(stdout) && fflush(stdout)==0);
    return 0;
}
