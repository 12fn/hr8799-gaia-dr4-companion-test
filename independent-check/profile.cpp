// Profile out all linear coefficients and differentiate chi^2 at the LS solution.
// Data columns: t, white EN projections, y, seven columns of a thin Q.
#include <cmath>
#include <algorithm>
#include <cassert>
constexpr int N=640;
struct XY { double x,y, xm,ym, xe,ye; };
inline XY ellipse(double m,double e) {
    double s=sin(m),c=cos(m), d=1-e*c;
    if(e>0){
        double E=m+((e<.6)?e*s:copysign(.85*e,s));
        for(int k=0;k<20;k++){
            s=sin(E); c=cos(E); d=1-e*c;
            double dm=(E-m-e*s)/d;
            if(fabs(dm)<1.e-14) break;
            E-=dm;
        }
    }
    double b=sqrt(1-e*e);
    return {c-e,b*s,-s/d,b*c/d,-1-s*s/d,b*c*s/d-e*s/b};
}
extern "C" double profile(const double *data, int n, double secE, double secN,
                           double mu, double amp, double endpoint, const double *p, double *grad) {
    assert(n<=N);
    const double a=p[0], e=p[1], M=p[2], w=p[3], h=p[4], O=p[5], P=p[6], ei=p[7], mi=p[8];
    double no=sqrt(mu/(a*a*a)), ni=2*M_PI*365.25/P;
    double sw=sin(w),cw=cos(w),so=sin(O),co=cos(O);
    // p and q are the along-scan projections onto node and transverse vectors.
    double F[N][5],der[N][6],R[N],ss[N],cc[N];
    XY inner[N];
    for (int j=0;j<n;j++){
        double t=data[11*j], S=data[11*j+1], C=data[11*j+2];
        if(j>=n-2){inner[j]=ellipse(ni*t+mi,ei); continue;}
        ss[j]=S;cc[j]=C;
        double U=S*so+C*co, V=S*co-C*so;
        auto f=ellipse(t*no+M,e);
        double u=f.x*cw-f.y*sw,v=f.x*sw+f.y*cw;
        double proj=amp*a*(U*u+h*V*v);
        double dx=amp*a*(U*cw+h*V*sw),dy=amp*a*(-U*sw+h*V*cw);
        der[j][2]=dx*f.xm+dy*f.ym;
        der[j][0]=(proj-1.5*t*no*der[j][2])/a;
        der[j][1]=dx*f.xe+dy*f.ye;
        der[j][3]=amp*a*(-U*v+h*V*u);
        der[j][4]=amp*a*V*v;
        der[j][5]=amp*a*(V*u-h*U*v);
        auto g=inner[j]=ellipse(ni*t+mi,ei);
        F[j][0]=S*g.x; F[j][1]=C*g.x; F[j][2]=S*g.y; F[j][3]=C*g.y; F[j][4]=proj;
    }
    // The final two times are H and G, replaced by two proper-motion rows.
    // For those rows compute unprojected coordinate pairs by differencing
    // the two Cartesian test orbit components, not their sum.
    double dx=endpoint*inner[n-1].x-inner[n-2].x,dy=endpoint*inner[n-1].y-inner[n-2].y;
    for(int k=0;k<2;k++){
        int j=n-2+k;
        double S=k?0.:secE,C=k?secN:0.;
        F[j][0]=S*dx; F[j][1]=C*dx; F[j][2]=S*dy; F[j][3]=C*dy;
        double U=S*so+C*co, V=S*co-C*so;
        double gx=amp*a*(U*cw+h*V*sw),gy=amp*a*(-U*sw+h*V*cw);
        for(int m=0;m<6;m++)der[j][m]=0;
        F[j][4]=0;
        for(int l=0;l<2;l++){
            double t=data[11*(n-2+l)], sign=l?endpoint:-1.;
            auto f=ellipse(t*no+M,e);
            double u=f.x*cw-f.y*sw,v=f.x*sw+f.y*cw;
            double proj=amp*a*(U*u+h*V*v);
            double dm=gx*f.xm+gy*f.ym;
            F[j][4]+=sign*proj;
            der[j][2]+=sign*dm;
            der[j][0]+=sign*(proj-1.5*t*no*dm)/a;
            der[j][1]+=sign*(gx*f.xe+gy*f.ye);
            der[j][3]+=sign*amp*a*(-U*v+h*V*u);
            der[j][4]+=sign*amp*a*V*v;
            der[j][5]+=sign*amp*a*(V*u-h*U*v);
        }
    }
    for(int j=0;j<n;j++) F[j][4]=data[11*j+3]-F[j][4];
    // Remove fixed design by orthogonal projection.
    for(int k=0;k<7;k++){
        double dot[5]={};
        for(int j=0;j<n;j++) for(int v=0;v<5;v++)dot[v]+=data[11*j+4+k]*F[j][v];
        for(int j=0;j<n;j++) for(int v=0;v<5;v++)F[j][v]-=data[11*j+4+k]*dot[v];
    }
    double z[4][5]={};
    for(int j=0;j<n;j++)for(int u=0;u<4;u++)for(int v=u;v<5;v++)z[u][v]+=F[j][u]*F[j][v];
    for(int k=0;k<4;k++) {
        for(int u=k+1;u<4;u++){
            double frac=z[k][u]/z[k][k];
            for(int v=u;v<5;v++) z[u][v]-=frac*z[k][v];
        }
    }
    double beta[4]={};
    for(int k=3;k>=0;k--){
        double d=z[k][4];
        for(int v=k+1;v<4;v++) d-=z[k][v]*beta[v];
        beta[k]=d/z[k][k];
    }
    double val=0;
    std::fill(grad,grad+9,0.);
    for(int j=0;j<n;j++){
        double r=F[j][4]; for(int v=0;v<4;v++)r-=F[j][v]*beta[v];
        val+=r*r; R[j]=r;
        for(int k=0;k<6;k++)grad[k]-=2*r*der[j][k];
    }
    for(int j=0;j<n;j++){
        double S,C;
        if(j>=n-2){
            S=(j==n-2?-1.:endpoint)*secE*R[n-2];
            C=(j==n-2?-1.:endpoint)*secN*R[n-1];
        } else { S=ss[j]*R[j]; C=cc[j]*R[j]; }
        double dX=-2*(S*beta[0]+C*beta[1]),dY=-2*(S*beta[2]+C*beta[3]);
        double dm=dX*inner[j].xm+dY*inner[j].ym;
        grad[6]-=dm*ni*data[11*j]/P;
        grad[7]+=dX*inner[j].xe+dY*inner[j].ye;
        grad[8]+=dm;
    }
    return val;
}
