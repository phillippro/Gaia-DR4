#include <zlib.h>
#include <cmath>
#include <vector>
#include <cstdio>
#include <cstdlib>
#include <cstring>
struct Point { long long id; double t,ra,dec; };
int main(int argc,char**argv){
 if(argc!=2)return 2;
 FILE* f=fopen(argv[1],"r"); if(!f)return 2;
 Point p;std::vector<Point> days[4000];
 while(fscanf(f,"%lld%lf%lf%lf",&p.id,&p.t,&p.ra,&p.dec)==4)
   for(int d=int(p.t)-7;d<=int(p.t)+7;d++)days[d].push_back(p);
 fclose(f);
 gzFile g=gzdopen(0,"rb");if(!g)return 2;gzbuffer(g,1<<20);
 long long nt=0,n=0; char s[4096];
 int off[12]={0,31,59,90,120,151,181,212,243,273,304,334};
 while(gzgets(g,s,sizeof s)){
   nt++; if(strlen(s)<80 || strncmp(s+15,"20",2)!=0 || strchr("sSvVrR",s[14]))continue;
   int y=10*(s[17]-48)+s[18]-48;if(y<17||y>19)continue;
   int m=10*(s[20]-48)+s[21]-48;if(m<1||m>12||(s[44]!='+'&&s[44]!='-'))continue;
   int day=(y-10)*365+2+off[m-1]+10*(s[23]-48)+(s[24]-48)-1;
   if(days[day].empty())continue;
   char dd[10]={};memcpy(dd,s+23,9);double t=day+atof(dd)-atoi(dd);
   char v[9]={};memcpy(v,s+51,6);
   double dec=atoi(s+45)+atoi(s+48)/60.+atof(v)/3600.;
   if(s[44]=='-')dec=-dec;
   memcpy(v,s+38,6);
   double ra=15.*(atoi(s+32)+atoi(s+35)/60.+atof(v)/3600.);
   for(const auto& q:days[day]){
    double dt=fabs(t-q.t),lim=5.+.7*dt;
    if(dt>7||fabs(dec-q.dec)>lim)continue;
    double dx=remainder(ra-q.ra,360.)*cos((dec+q.dec)*M_PI/360.);
    if(hypot(dx,dec-q.dec)>lim)continue;
    n++; printf("%lld|%.9f|%.10f|%.10f|%.3s|%.12s|%.5s|%.1s|%.6s\n",q.id,t,ra,dec,s+77,s,s+65,s+70,s+71);
   }
 }
 fprintf(stderr,"rows=%lld nearby=%lld\n",nt,n);if(!gzeof(g))return 4;
 return gzclose(g)!=Z_OK;
}
