// This fragment is included inside Data. One unspecified GRAVITY visit can
// have a larger independent 2D error. The prior is 1/2 on no extra error,
// otherwise uniform over eligible dates and a discrete logarithmic scale.
// An analytic rank-two update retains all camera cross-covariances.
    double change(const double *z,const double *s,double *result) const{
        assert(ngr>=1 && ngr<=64);
        const double h=sq(s[4]);
        double stats[64][5]={};int group[128];
        double rows[128][5]; int ngood=0;
        for(int i=0;i<ni;++i){
            const Img &a=im[i];
            if(a.cam>=ngr)continue;
            double x=z[2*i]-a.x,y=a.twod?z[2*i+1]-a.y:0.;
            double xx=a.xx+sq(s[0]),xy=a.twod?a.xy:0.,yy=a.twod?a.yy+sq(s[0]):1.,det=xx*yy-xy*xy;
            double u=yy/det,v=-xy/det,w=a.twod?xx/det:0.,dx=u*x+v*y,dy=v*x+w*y;
            double *row=rows[ngood++];
            row[0]=u;row[1]=v;row[2]=w;row[3]=dx;row[4]=dy;
            group[ngood-1]=a.cam;double *k=stats[a.cam];
            k[0]+=u*h;k[1]+=v*h;k[2]+=w*h;k[3]+=dx;k[4]+=dy;
        }
        if(!ngood)return 0.;

        double val[1024],top=0.;
        for(int i=0;i<ngood;++i){
            const double *row=rows[i],*k=stats[group[i]];
            const double p=1.+k[0],r=1.+k[2],q=k[1],sx=k[3],sy=k[4];
            const double den=h/(p*r-q*q);
            const double ax=r*den,ay=-q*den,az=p*den;
            const double bx=ax*sx+ay*sy,by=ay*sx+az*sy;
            double u=row[0],v=row[1],w=row[2],x=row[3]-u*bx-v*by,y=row[4]-v*bx-w*by;
            // Block i,i of the inverse of the full covariance matrix.
            double a=u-(u*u*ax+2.*u*v*ay+v*v*az);
            double b=v-(u*v*ax+(u*w+v*v)*ay+v*w*az);
            double c=w-(v*v*ax+2.*v*w*ay+w*w*az);
            double scale=.05*.05;
            for(int j=0;j<8;++j,scale*=4.){
                const double A=1.+scale*a,B=scale*b,C=1.+scale*c,D=A*C-B*B;
                const double delta=.5*(scale*(C*x*x-2.*B*x*y+A*y*y)/D-std::log(D));
                val[8*i+j]=delta;top=std::max(top,delta);
            }
        }
        double sum=0.;
        for(int i=0;i<8*ngood;++i){
            sum+=std::exp(val[i]-top);
            if(result)result[i]=val[i];
        }
        return top+std::log(.5*std::exp(-top)+.5*sum/(8*ngood));
    }

