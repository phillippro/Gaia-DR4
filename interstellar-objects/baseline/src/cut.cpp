#include <cstdio>
#include <cmath>
#include <cstdlib>
#include <vector>
#include <fstream>
#include <string>
#include <zlib.h>
using namespace std;
struct Target{long long id;double t,ra,dec,x,y;};
const double rad=M_PI/180.;
int main(int argc,char** argv){
 if(argc!=3)return 2;
 vector<vector<Target>> bins(5000); Target p;
 ifstream f(argv[1]);while(f>>p.id>>p.t>>p.ra>>p.dec>>p.x>>p.y){
 for(int j=int(p.t)-4;j<=int(p.t)+4;j++)bins.at(j).push_back(p);}
 gzFile inp=gzopen(argv[2],"rb");if(!inp)return 1;gzbuffer(inp,1024*1024);
 long long nr=0,n=0,keep=0;char s[4096];
 while(gzgets(inp,s,sizeof s)){
 nr++; if(s[15]!='2'||s[16]!='0'||s[14]=='s'||s[14]=='v'||s[14]=='r'||s[14]=='R')continue;
 int y=10*(s[17]-48)+s[18]-48;
 if(y<16||y>20)continue;
 int m=(s[20]-48)*10+s[21]-48;
 if(m<1 || m>12 || (s[44]!='-' && s[44]!='+'))continue;
 char dd[10]={}; for(int i=0;i<9;i++)dd[i]=s[23+i];
 double t=(y-10)*365+(y-9)/4+int(30.6001*(m+(m<=2?13:1)))-(m<=2?428:63)+atof(dd)-1;
 // January -> 0, March -> 59 (+ leap year)
 if(m>=3 && y%4==0)t++;
 if(t<2526 || t>3674 || bins[(int)t].empty())continue;
 n++;
 double dec=atoi(s+45)+atoi(s+48)/60.+atof(s+51)/3600.;if(s[44]=='-')dec=-dec;
 double ra=15*(atoi(s+32)+atoi(s+35)/60.+atof(s+38)/3600.);
 for(const auto& a:bins[(int)t]){
 double dt=t-a.t;if(fabs(dt)>4)continue;
 double dy=dec-a.dec-dt*a.y;if(fabs(dy)>6)continue;
 double dx=remainder(ra-a.ra,360.)*cos(a.dec*rad)-dt*a.x;
 if(dx*dx+dy*dy>36)continue;
 keep++;printf("%lld,%.8f,%.9f,%.9f,%.3s,%.12s,%.5s,%.1s,%.6s\n",a.id,t,ra,dec,s+77,s,s+65,s+70,s+71);
 }
 }
 fprintf(stderr,"input=%lld in_range=%lld pairs=%lld\n",nr,n,keep);
 if(!gzeof(inp))return 3;return gzclose(inp)!=Z_OK;
}
