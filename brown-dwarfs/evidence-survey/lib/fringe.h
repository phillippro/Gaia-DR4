// Optional mixture over alternate sky locations for selected GRAVITY nights.
// Each observing time occurs once. Include the common registration shift per
// camera (or year) *inside* the mixture. The change is relative to the single
// proposal ellipse in im[]. The proposal itself is used only for sampling.
    struct Knot { double x,y,a,b,c,lw; };
    struct Part {double a=0.,b=0.,c=0.,u=0.,v=0.,ll=0.;};
    struct Night {int index;std::vector<Knot> options;};
    std::vector<Night> fringes;
    std::vector<int> groups;
    void add_night(int i,int n,const double *src){
        assert(i>=0 && i<ni && im[i].twod && im[i].cam<ngr && n>=1 && n<=20);
        for(const auto &q:fringes)assert(q.index!=i);
        int g=im[i].cam;
        if(std::find(groups.begin(),groups.end(),g)==groups.end())groups.push_back(g);
        Night q;q.index=i;
        double tot=0.;
        for(int j=0;j<n;j++,src+=6){
            assert(src[2]>0. && src[2]*src[4]>sq(src[3]) && src[5]>0.);
            q.options.push_back({src[0],src[1],src[2],src[3],src[4],std::log(src[5])});
            tot+=src[5];
        }
        assert(std::abs(tot-1.)<1.e-6);
        fringes.push_back(q);
        assert(fringes.size()<=6);
    }
    static inline Part component(const Knot &k,double E,double N,double f){
        const double x=E-k.x,y=N-k.y,a=k.a+f,c=k.c+f,b=k.b,det=a*c-b*b;
        const double p=c/det,q=-b/det,r=a/det,dx=p*x+q*y,dy=q*x+r*y;
        return {p,q,r,dx,dy,k.lw-.5*(x*dx+y*dy+std::log(det))};
    }
    static inline Part plus(Part x,Part y){
        return {x.a+y.a,x.b+y.b,x.c+y.c,x.u+y.u,x.v+y.v,x.ll+y.ll};
    }
    static inline double finish(Part x,double h){
        const double a=1.+h*x.a,b=h*x.b,c=1.+h*x.c,det=a*c-b*b;
        return x.ll+.5*(h*(c*sq(x.u)+a*sq(x.v)-2.*b*x.u*x.v)/det-std::log(det));
    }
    static inline double ladd(double x,double y){
        const double q=std::max(x,y),d=q-std::min(x,y);
        return d>43.?q:q+std::log1p(std::exp(-d));
    }
    // Return distribution over the individual fringe numbers as a derived
    // quantity only. Rank probabilities are marginalized over other visits.
    double fringe_delta(const double *z,const double *s,double *allocation)const{
        double ans=0.,h=sq(s[4]),f=sq(s[0]);
        if(allocation)for(int i=0;i<int(fringes.size())*20;i++)allocation[i]=-1.e300;
        for(int group:groups){
            Part ref,common,terms[6][20];
            int ids[6]={},counts[6]={},idx[6]={};
            int n=0;
            for(int i=0;i<ni;i++){
                const Img &r=im[i];if(r.cam!=group)continue;
                assert(r.twod);
                double e=z[2*i],u=z[2*i+1];
                Part a=component({r.x,r.y,r.xx,r.xy,r.yy,0.},e,u,f);
                ref=plus(ref,a);
                bool active=false;
                for(int j=0;j<int(fringes.size());j++){
                    const Night &k=fringes[j];
                    if(k.index!=i)continue;
                    ids[n]=j;counts[n]=k.options.size();
                    for(int b=0;b<counts[n];b++)terms[n][b]=component(k.options[b],e,u,f);
                    n++;active=true;break;
                }
                if(!active)common=plus(common,a);
            }
            assert(n>=1);
            double total=-1.e300;
            do{
                Part t=common;
                for(int i=0;i<n;i++)t=plus(t,terms[i][idx[i]]);
                const double l=finish(t,h);
                total=ladd(total,l);
                if(allocation)for(int i=0;i<n;i++){
                    double &r=allocation[ids[i]*20+idx[i]];
                    r=ladd(r,l);
                }
                int i=0;
                while(i<n && ++idx[i]==counts[i])idx[i++]=0;
                if(i==n)break;
            }while(true);
            if(allocation)for(int i=0;i<n;i++)for(int j=0;j<counts[i];j++){
                double &r=allocation[ids[i]*20+j];
                r=std::exp(r-total);
            }
            ans+=total-finish(ref,h);
        }
        return ans;
    }

