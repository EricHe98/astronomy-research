// Fixed-step DOP853 in astrocentric Cartesian coordinates. Feed SciPy's
// published tableau at run time. Return midpoints, sky distances and speeds.
#include <cmath>
#include <algorithm>
using namespace std;
static void rhs(const double *q, const double *mu, double *d) {
    const double *b=q, *c=q+6;
    double rb=0., rc=0., sep=0.;
    for(int l=0;l<3;l++) {
        rb+=b[l]*b[l]; rc+=c[l]*c[l]; sep+=(c[l]-b[l])*(c[l]-b[l]);
        d[l]=b[l+3]; d[l+6]=c[l+3];
    }
    rb=1/(rb*sqrt(rb)); rc=1/(rc*sqrt(rc)); sep=1/(sep*sqrt(sep));
    for(int l=0;l<3;l++) {
        double x=b[l]*rb, y=c[l]*rc, w=(c[l]-b[l])*sep;
        d[3+l]=-(mu[0]+mu[1])*x+mu[2]*(w-y);
        d[9+l]=-(mu[0]+mu[2])*y-mu[1]*(w+x);
    }
}
static void step(const double *q, double *out, double h, const double *mu, const double *ab) {
    double k[12][12];
    rhs(q,mu,k[0]);
    for(int i=1;i<=12;i++) {
        double v[12]={};
        for(int j=0;j<i;j++) {
            double a=ab[12*i+j];
            if(a!=0) for(int l=0;l<12;l++) v[l]+=a*k[j][l];
        }
        for(int l=0;l<12;l++)out[l]=q[l]+v[l]*h;
        if(i<12)rhs(out,mu,k[i]);
    }
}
static double slope(const double *p){return p[0]*p[3]+p[1]*p[4];}
extern "C" int run(const double *q0,const double *mu,const double *ab,double h,double span,double *store,int cap){
    double a[12],b[12],v[12],f[12];
    int n=0;
    step(q0,a,-h,mu,ab);
    for(int k=-1;k*h<span;k++){
        step(a,b,h,mu,ab);
        for(int i:{0,6}){
            if(a[i+2]<0 || slope(a+i)>=0 || slope(b+i)<0) continue;
            double t=h*slope(a+i)/(slope(a+i)-slope(b+i));
            for(int m=0;m<3;m++){
                step(a,v,t,mu,ab);
                if(m==2)break;
                rhs(v,mu,f);
                t-=slope(v+i)/(v[i+3]*v[i+3]+v[i+4]*v[i+4]+v[i]*f[i+3]+v[i+1]*f[i+4]);
            }
            if(n>=cap) return -1;
            store[4*n]=i/6;
            store[4*n+1]=k*h+t;
            store[4*n+2]=hypot(v[i],v[i+1]);
            store[4*n+3]=hypot(v[i+3],v[i+4]);
            n++;
        }
        copy(b,b+12,a);
    }
    return n;
}
