// Cartesian shooting for the registered NFW/flat-LCDM impulse experiment.
#include <algorithm>
#include <array>
#include <cmath>

using State = std::array<double, 6>;

extern "C" void transfer(double *input, double start, double end, int steps,
                         double scale, double gm, double h, double om) {
    const double phase = std::asinh(std::sqrt((1-om)/om));
    const double rate = 1.5*h*std::sqrt(1-om);
    auto derivative = [&](double t, const State& y) {
        const double r = std::max(1., std::hypot(y[0], y[1], y[2]));
        const double x = r/scale;
        const double sinh_t = std::sinh(phase-rate*t);
        const double k = h*h*(1-om)*(1-.5/(sinh_t*sinh_t));
        const double coeff = k-gm*(std::log1p(x)-x/(1+x))/(r*r*r);
        return State{y[3],y[4],y[5],coeff*y[0],coeff*y[1],coeff*y[2]};
    };
    auto increment = [](State y, const State& slope, double f) {
        for (int i=0; i<6; ++i) y[i] += f*slope[i];
        return y;
    };
    State y;
    std::copy_n(input, 6, y.begin());
    const double dt = (end-start)/steps;
    for (int i=0; i<steps; ++i) {
        const double t=start+i*dt;
        const auto a=derivative(t,y);
        const auto b=derivative(t+.5*dt,increment(y,a,.5*dt));
        const auto c=derivative(t+.5*dt,increment(y,b,.5*dt));
        const auto d=derivative(t+dt,increment(y,c,dt));
        for (int j=0; j<6; ++j) y[j]+=dt*(a[j]+2*b[j]+2*c[j]+d[j])/6;
    }
    std::copy(y.begin(),y.end(),input);
}
