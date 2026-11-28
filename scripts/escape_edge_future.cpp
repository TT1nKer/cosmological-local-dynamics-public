// Newtonian trajectories in physical Mpc and time H0*t. Certificates are
// sufficient for the specified common future with fixed finite-mass halos.
#include <algorithm>
#include <array>
#include <cmath>
#include <vector>

using Vec = std::array<double,3>;
static Vec add(Vec x, const Vec& y, double c) {
    for (int j=0; j<3; ++j) x[j] += c*y[j];
    return x;
}
static double dot(const Vec& x, const Vec& y) {
    return x[0]*y[0]+x[1]*y[1]+x[2]*y[2];
}
static double length(const Vec& x) {return std::sqrt(dot(x,x));}
static double invcube(double d2) {return 1./(d2*std::sqrt(d2));}

struct Source {Vec d; double mu;};
struct Epoch {double a, alpha; Vec common, offset; double separation;};
struct Model {
    double mu, core, external_core, rlambda, external_max;
    std::vector<Source> neighbors;
    Vec offset0; double merge_time;
    Epoch epoch(double t) const {
        const double w=std::sqrt(.7);
        double a=std::pow(std::sinh(std::asinh(std::sqrt(.7/.3))+1.5*w*t)/std::sqrt(.7/.3),2./3.);
        Vec k = merge_time>0. ? add({},offset0,std::exp(-t/merge_time)) : Vec{};
        Epoch e{a,.7-.15/(a*a*a),{},k,length(k)};
        for (auto& s: neighbors) {
            double inv=invcube(a*a*dot(s.d,s.d)+external_core*external_core);
            e.common=add(e.common,s.d,a*s.mu*inv);
        }
        return e;
    }
    Vec accel(const Vec& x, const Epoch& e) const {
        Vec g=add(add({},e.common,-1.),x,e.alpha);
        if (merge_time>0.) {
            for (double sign: {-1.,1.}) {
                Vec dr=add(add({},e.offset,sign),x,-1.);
                g=add(g,dr,.5*mu*invcube(dot(dr,dr)+core*core));
            }
        } else {
            g=add(g,x,-mu*invcube(dot(x,x)+core*core));
        }
        for (auto& s: neighbors) {
            Vec dr=add(add({},s.d,e.a),x,-1.);
            g=add(g,dr,s.mu*invcube(dot(dr,dr)+external_core*external_core));
        }
        return g;
    }
    int classify(const Vec& x, const Vec& v, const Epoch& e) const {
        double r=length(x);
        // The common mode is bounded by sum(mu/D^2), decreasing thereafter.
        double common_bound=0.;
        for (auto& s: neighbors) common_bound+=s.mu/(e.a*e.a*dot(s.d,s.d));
        if (r>e.separation && dot(x,v)>0. &&
            e.alpha*r>mu/std::pow(r-e.separation,2)+external_max+common_bound) return 1;
        if (r>=1.15*rlambda) return 0;
        double v2=dot(v,v);
        double L=std::sqrt(std::max(0.,r*r*v2-std::pow(dot(x,v),2)));
        double potential=-mu/std::sqrt(r*r+core*core);
        if (merge_time>0.) {
            Vec rm=add(x,e.offset,-1.), rp=add(x,e.offset,1.);
            potential=-.5*mu*(1./std::sqrt(dot(rm,rm)+core*core)+1./std::sqrt(dot(rp,rp)+core*core));
        }
        double energy=.5*v2+potential-.5*e.alpha*r*r;
        // Include the limiting angular-momentum barrier radius. A trial radius
        // is sufficient for the proof even when its Newton iteration is inexact.
        double opt=rlambda;
        for (int k=0;k<8;++k) {
            double b2=opt*opt, s2=b2+core*core;
            double term=mu*invcube(s2);
            double fun=b2*b2*(term-.7)-L*L;
            double slope=opt*b2*(4*(term-.7)-3*b2*term/s2);
            if (slope>=-1e-12) break;
            opt=std::clamp(opt-fun/slope,.4*rlambda,1.05*rlambda);
        }
        for (double c: {opt/rlambda,.55,.65,.75,.85,.93,1.,1.07,1.15}) {
            double b=c*rlambda;
            if (r>=b) continue;
            double impulse=0.;
            for (auto& s: neighbors) {
                double gap=e.a*length(s.d)-b;
                if (gap<=0.) {impulse=INFINITY; break;}
                impulse+=2*s.mu*b/(3*std::sqrt(.7)*gap*gap*gap);
            }
            if (!std::isfinite(impulse)) continue;
            // In the shrinking-pair scenario, potential work is bounded by maximum
            // Plummer acceleration times remaining source displacement. Its torque
            // is bounded by subtracting the zero-torque central force and using
            // the force Lipschitz constant mu/core^3.
            double source_work=2*mu*e.separation/(3*std::sqrt(3.)*core*core);
            double pair_impulse=mu*e.separation*merge_time/(core*core*core);
            double lmin=std::max(0.,L-b*(impulse+pair_impulse));
            double gap=std::max(b-e.separation,0.);
            double barrier=-mu/std::sqrt(gap*gap+core*core)-.35*b*b+.5*lmin*lmin/(b*b);
            double vmax=std::sqrt(std::max(0.,2*(barrier+mu/core+.35*b*b)));
            if (energy+vmax*impulse+source_work < barrier-1e-10) return -1;
        }
        return 0;
    }
};

extern "C" void classify_edge(int n, const double* x0, const double* v0,
    double mu, double core, double extcore, int ns, const double* xyzmu,
    const double* offset0, double merge_time, double duration, int steps, int* labels, double* times) {
    Model model{mu,core,extcore,std::cbrt(mu/.7),0.,{},{offset0[0],offset0[1],offset0[2]},merge_time};
    for (int i=0; i<ns; ++i) {
        const double* c=xyzmu+4*i;
        model.neighbors.push_back({{c[0],c[1],c[2]},c[3]});
        model.external_max+=2*c[3]/(3*std::sqrt(3.)*extcore*extcore);
    }
    const double h=duration/steps;
    std::vector<Epoch> ep;
    for (int i=0;i<=2*steps;++i) ep.push_back(model.epoch(.5*h*i));
    #pragma omp parallel for schedule(dynamic,32) if(n>=128)
    for (int k=0;k<n;++k) {
        Vec x{x0[3*k],x0[3*k+1],x0[3*k+2]}, v{v0[3*k],v0[3*k+1],v0[3*k+2]};
        labels[k]=0; times[k]=duration;
        for (int i=0;i<=steps;++i) {
            if (i%12==0 || i==steps) {
                labels[k]=model.classify(x,v,ep[2*i]);
                if (labels[k]) {times[k]=i*h; break;}
            }
            if (i==steps) break;
            const Epoch& mid=ep[2*i+1];
            Vec a=model.accel(x,ep[2*i]), v2=add(v,a,h/2);
            Vec b=model.accel(add(x,v,h/2),mid), v3=add(v,b,h/2);
            Vec c=model.accel(add(x,v2,h/2),mid), v4=add(v,c,h);
            Vec d=model.accel(add(x,v3,h),ep[2*i+2]);
            for (int j=0;j<3;++j) {
                x[j]+=h/6*(v[j]+2*v2[j]+2*v3[j]+v4[j]);
                v[j]+=h/6*(a[j]+2*b[j]+2*c[j]+d[j]);
            }
        }
    }
}
