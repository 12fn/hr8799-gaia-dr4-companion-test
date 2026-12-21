// Streaming diagnostics for one REBOUND simulation per worker.
#include <math.h>
#include <string.h>
#include "rebound.h"

typedef struct {double x,y,z;} V;
static inline V minus(V a,V b){return (V){a.x-b.x,a.y-b.y,a.z-b.z};}
static inline V shift(V a,V b,double f){return (V){a.x+b.x*f,a.y+b.y*f,a.z+b.z*f};}
static inline V cross(V a,V b){return (V){a.y*b.z-a.z*b.y,a.z*b.x-a.x*b.z,a.x*b.y-a.y*b.x};}
static inline double dot(V a,V b){ return a.x*b.x+a.y*b.y+a.z*b.z; }
static inline double norm(V a){return sqrt(dot(a,a));}
static inline double angle(V a,V b){
    double cosi=dot(a,b)/(norm(a)*norm(b));
    return acos(fmax(-1,fmin(1,cosi)))*(180/M_PI);
}
static inline V pos(struct reb_particle p){return (V){p.x,p.y,p.z};}
static inline V vel(struct reb_particle p){return (V){p.vx,p.vy,p.vz};}

typedef struct {
    double lo[4],hi[4],last_in[4],max_gap[4],amin[4],amax[4];
    double emin[5],emax[5],efin[5],tilo,tihi,rmsmax,qmin;
    double t,tlow,first_q,first_rms,energy0,errmax,errend,next_energy;
    double impact,escape,prev_rv[6][6];
} Stats;
static Stats d;
void init(double* lo, double* hi, double E){
    memset(&d,0,sizeof(d));
    for(int j=0;j<4;j++){d.lo[j]=lo[j]; d.hi[j]=hi[j]; d.amin[j]=1e30;}
    for(int j=0;j<5;j++) d.emin[j]=1e30;
    d.tilo=d.qmin=1e30;
    d.energy0=E;
    d.first_q=d.first_rms=-1;
}
void restore(Stats *old){ d=*old; }
static void energy(struct reb_simulation *s){
    d.errend=fabs((reb_simulation_energy(s)-d.energy0)/d.energy0);
    d.errmax=fmax(d.errmax,d.errend);
}
void get_stats(struct reb_simulation *s,Stats *out){ energy(s); *out=d; }

void observe(struct reb_simulation *s) {
    const int n=s->N, first=n-4;
    const struct reb_particle *p=s->particles;
    const double t=s->t;
    if (t<d.t || !s->is_synchronized){d.escape=-1; reb_simulation_stop(s); return;}
    if(t>=d.next_energy){energy(s);d.next_energy=t+100;}
    V H={0}, h[4],hc={0};
    V X=pos(p[0]),U=vel(p[0]);
    double mass=p[0].m,old_e=d.efin[0];
    for(int i=1;i<n;i++){
        const V x=pos(p[i]),v=vel(p[i]);
        // Distant, outbound and energetically unbound relative to the remaining system.
        if(dot(x,x)>1e6 && dot(x,v)>0){
            double mt=0;
            V cen={0}, u={0};
            for(int j=0;j<n;j++)if(j!=i){
                mt+=p[j].m; cen=shift(cen,pos(p[j]),p[j].m); u=shift(u,vel(p[j]),p[j].m);
            }
            V dx=shift(x,cen,-1/mt),dv=shift(v,u,-1/mt);
            if(norm(dx)>1000 && dot(dx,dv)>0 && dot(dv,dv)*norm(dx)>2*s->G*(mt+p[i].m)) d.escape=i;
        }
        for(int j=0;j<i;j++){
            V dr=minus(x,pos(p[j]));
            double R=p[j].r+(j==0?0:p[i].r);
            double rr=dot(dr,dr);
            if(rr<R*R) d.impact=10*j+i;
            // Check between IAS15 samples near contact by osculating periapse
            // at a minimum bracketed by inward and outward motion.
            if(rr<16*R*R){
                V dv=minus(v,vel(p[j]));
                double rv=dot(dr,dv);
                if(rv>=0 && d.prev_rv[j][i]<0){
                    V l=cross(dr,dv);
                    double mu=s->G*(p[j].m+p[i].m),pl=dot(l,l)/mu;
                    double ecc=sqrt(fmax(0,1+pl*(dot(dv,dv)/mu-2/sqrt(rr))));
                    if(pl/(1+ecc)<R) d.impact=10*j+i;
                }
                d.prev_rv[j][i]=rv;
            } else d.prev_rv[j][i]=0;
        }
        // Jacobi relative position and velocity, enclosed mass and reduced mass.
        const V r=minus(x,X),u=minus(v,U),l=cross(r,u);
        const double m=p[i].m, f=m/(mass+m),mu=s->G*(mass+m);
        const double radius=norm(r), inva=2/radius-dot(u,u)/mu, pl=dot(l,l)/mu;
        const double e=sqrt(fmax(0,1-pl*inva));
        int k=i-first;
        d.emin[k+1]=fmin(d.emin[k+1],e);d.emax[k+1]=fmax(d.emax[k+1],e);d.efin[k+1]=e;
        if(k<0){
            hc=l;
            d.qmin=fmin(d.qmin,pl/(1+e));
            if(d.qmin<.05 && d.first_q<0)d.first_q=t;
            double low=e<=.2;
            if((old_e<=.2)!=(e<=.2)) low=(.2-fmin(e,old_e))/fabs(e-old_e);
            d.tlow+=low*(t-d.t);
        }else{
            H=shift(H,l,mass*f);h[k]=l;
            if(radius>=d.lo[k] && radius<=d.hi[k]) d.last_in[k]=t;
            d.max_gap[k]=fmax(d.max_gap[k],t-d.last_in[k]);
            d.amin[k]=fmin(d.amin[k],1/inva);d.amax[k]=fmax(d.amax[k],1/inva);
        }
        X=shift(X,r,f); U=shift(U,u,f);mass+=m;
    }
    if(first==2){ double I=angle(hc,H); d.tilo=fmin(d.tilo,I);d.tihi=fmax(d.tihi,I); }
    double ss=0;
    for(int i=1;i<4;i++)for(int j=0;j<i;j++){double a=angle(h[i],h[j]);ss+=a*a;}
    d.rmsmax=fmax(d.rmsmax,sqrt(ss/6));
    if(d.rmsmax>10 && d.first_rms<0)d.first_rms=t;
    d.t=t;
    if(d.impact || d.escape)reb_simulation_stop(s);
}
