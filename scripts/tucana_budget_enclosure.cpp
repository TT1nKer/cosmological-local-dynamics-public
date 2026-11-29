// Interval outer sets in comoving coordinates. Every admissible controlled
// orbit is enclosed up to its first entry into the 300-kpc sphere.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <vector>

struct Box { double lo,hi; };
struct Step {double al,au,dl,du;};
constexpr double b=300, pad=1e-8;
double minabs(Box z){return std::max({0.,z.lo,-z.hi});}
Box sum(Box a,Box v){return {a.lo+v.lo-pad,a.hi+v.hi+pad};}
Box advance(Box a,Box v,double dl,double du){
    return {a.lo+v.lo*(v.lo<0?du:dl)-pad, a.hi+v.hi*(v.hi>0?du:dl)+pad};
}
Box sweep(Box a,Box v,double du){
    return {a.lo+std::min(0.,v.lo)*du-pad,a.hi+std::max(0.,v.hi)*du+pad};
}
Box proper(Box q,Step t){
    return {q.lo*(q.lo<0?t.au:t.al)-pad,q.hi*(q.hi>0?t.au:t.al)+pad};
}
// Bound each projected force with the least radius permitted by the box
// and the largest direction cosine in it. The unobserved third axis is free.
Box force(Box z,double other_min,double rmin,double g){
    auto ratio=[&](double extent){
        if(extent<=0)return 0.;
        return std::min({1.,extent/rmin,extent/std::hypot(extent,other_min)+pad});
    };
    return {-g*ratio(z.hi)-pad,g*ratio(-z.lo)+pad};
}
int main(int argc,char**argv){
    if(argc!=10 && argc!=12)return 2;
    const double budget=std::atof(argv[1]),dv=std::atof(argv[3]),di=std::atof(argv[4]);
    const int n=std::atoi(argv[2]);
    const double X=std::atof(argv[5]),Y=std::atof(argv[6]),B=std::atof(argv[7]);
    const double rs=std::atof(argv[8]),gm=std::atof(argv[9]);
    const double vlo=argc==12?std::atof(argv[10]):-4000.;
    const double vhi=argc==12?std::atof(argv[11]):4000.;
    const double h=.0674,om=.315;
    auto gravity=[&](double r){
        const double v=r/rs;
        return (1.+1e-9)*gm*(std::log1p(v)-v/(1.+v))/(r*r)+pad;
    };
    auto dlam=[&](double a){return 1./(h*std::sqrt(om*a*a*a+(1-om)*std::pow(a,6)));};
    std::vector<Step> grid;
    const double da=(1.-.299)/n;
    for(int i=0;i<n;i++){
        double u=1.-i*da,l=u-da;
        grid.push_back({l-pad,u+pad,da*dlam(u)-pad,da*dlam(l)+pad});
    }
    const double cap=gravity(b);
    int bins=0,unresolved=0;
    double nearest=1e9,wlo=4000,whi=-4000;
    for(double ix=127.;ix<budget;ix+=di){
        const double jx=std::min(budget,ix+di)+pad;
        const double jy=std::sqrt(std::max(0.,budget*budget-ix*ix))+pad;
        for(double w=vlo;w<vhi;w+=dv){
            ++bins;
            Box x{X-pad,X+pad},y{Y-pad,Y+pad};
            // At least 127 km/s of the x variation must have the helpful sign
            // by the earlier scalar bound. Only the remainder can oppose it.
            Box px{B+h*X-jx-pad,B+h*X+(jx-127.)+pad};
            // The transverse initial speed is free. Recenter it by half the
            // signed variation imbalance. Positive and negative impulses then
            // span a single interval of width Jy, including every prefix.
            Box py{w+h*Y-.5*jy-pad,std::min(vhi,w+dv)+h*Y+.5*jy+pad};
            double best=1e9;
            for(auto s:grid){
                // Coarse tube valid throughout the step, even for an arbitrary
                // impulse time. The effective momentum interval already carries
                // the entire component budget and accumulates only gravity.
                double c=cap*s.au*s.au*s.au+pad;
                Box tx=proper(sweep(x,sum(px,{-c*s.du,c*s.du}),s.du),s);
                Box ty=proper(sweep(y,sum(py,{-c*s.du,c*s.du}),s.du),s);
                double xmin=minabs(tx),ymin=minabs(ty),r=std::hypot(xmin,ymin);
                best=std::min(best,r);
                if(r<=b){++unresolved;wlo=std::min(wlo,w);whi=std::max(whi,w+dv);break;}
                double f=gravity(std::max(b,r-pad))*s.au*s.au*s.au+pad;
                Box fx=force(tx,ymin,r-pad,f),fy=force(ty,xmin,r-pad,f);
                // q(next) = q + dLambda p + integral (Lambda_next-Lambda) force.
                x=advance(advance(x,px,s.dl,s.du),fx,.5*s.dl*s.dl,.5*s.du*s.du);
                y=advance(advance(y,py,s.dl,s.du),fy,.5*s.dl*s.dl,.5*s.du*s.du);
                px=advance(px,fx,s.dl,s.du);py=advance(py,fy,s.dl,s.du);
            }
            nearest=std::min(nearest,best);
        }
    }
    std::printf("%d %d %.10f %.6f %.6f\n",bins,unresolved,nearest,wlo,whi);
    return 0;
}
