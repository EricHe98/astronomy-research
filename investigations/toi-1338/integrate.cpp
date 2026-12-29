// Newtonian four-body motion, sixth-order symmetric composition of leapfrogs.
// Yoshida (1990) solution A. Compare against independent DOP853 in sky.py.
#include <cmath>
#include <algorithm>

namespace {
constexpr double G = .0002959122082855911;
constexpr double a = .78451361047755726382, b = .23557321335935813368;
constexpr double c = -1.17767998417887100695;
constexpr double weights[] = {a,b,c,1-2*(a+b+c),c,b,a};

void drift(double h, double *q) {
    for(int i=0;i<24;i+=6)
        for(int j=0;j<3;j++) q[i+j]+=h*q[i+j+3];
}

void kick(double h, const double *m,double *q) {
    for(int i=0;i<4;i++) for(int j=i+1;j<4;j++) {
        double d[3], r=0;
        for(int k=0;k<3;k++) {
            d[k]=q[6*j+k]-q[6*i+k];
            r+=d[k]*d[k];
        }
        double p=h*G/(r*std::sqrt(r));
        for(int k=0;k<3;k++) {
            q[6*i+k+3]+=p*m[j]*d[k];
            q[6*j+k+3]-=p*m[i]*d[k];
        }
    }
}
}

extern "C" void advance(int n, const double *times,double *q,
                        const double *mass,double step,double *out) {
    double t=1300.;
    for (int i=0;i<n;i++) {
        double dt=times[i]-t;
        int count=std::max(1,static_cast<int>(std::ceil(std::abs(dt)/step)));
        double h=dt/count;
        for(int j=0;j<count;j++) {
            for(double w: weights) {
                drift(h*w/2,q);
                kick(h*w,mass,q);
                drift(h*w/2,q);
            }
        }
        std::copy(q,q+24,out+24*i);
        t=times[i];
    }
}
