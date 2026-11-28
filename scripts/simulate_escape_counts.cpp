// First outward crossing of the source surface in a prescribed harmonic potential.
// stdin rows: squared angular momentum, critical barrier. stdout: aggregate counts.
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>

constexpr double R = 0.4, L = R * R;
const double omega2 = 1 / (R * L) - 1, frequency = std::sqrt(omega2 - 3);
const double pi = std::acos(-1.0);

struct Field { double profile, slope; };

Field field(double x, double y) {
    const double u = (x*x + y*y) / L;
    if (u >= 1) return {0, 0};
    const double h = 1 - u, a = (u - 0.38) / 0.13;
    const double bump = 1.5 * std::exp(-a*a), base = 0.42 + bump;
    return {h*h*h*base, -3*h*h*base - h*h*h*2*a*bump/0.13};
}

int escaping(double j, double barrier, double deficit, double eps, double dt, int phases) {
    const double radial2 = 2*(barrier - eps*deficit + 1/R + L/2) - j/L;
    if (radial2 <= 0) throw std::runtime_error("launch does not enter");
    const double c = std::cos(frequency*dt), s = std::sin(frequency*dt);
    int count = 0;
    for (int k = 0; k < phases; ++k) {
        const double angle = 2*pi*(k + 0.371)/phases;
        double sn = std::sin(angle), cs = std::cos(angle);
        double x = R, y = 0, vx = -std::sqrt(radial2), vy = std::sqrt(j)/R;
        double force = -omega2, rate = 0, work = 0;
        bool returned = false;
        for (int step = 0; step*dt < 1.5; ++step) {
            vx += 0.5*dt*force*x;
            vy += 0.5*dt*force*y;
            x += dt*vx;
            y += dt*vy;
            const double next_sn = sn*c + cs*s;
            cs = cs*c - sn*s;
            sn = next_sn;
            const Field f = field(x, y);
            const double next_rate = frequency*cs*f.profile;
            work += 0.5*dt*(rate + next_rate);  // work divided by epsilon
            if (x*x + y*y >= L) {
                if (work > deficit) ++count;
                returned = true;
                break;
            }
            rate = next_rate;
            force = -omega2 - 2*eps*sn*f.slope/L;
            vx += 0.5*dt*force*x;
            vy += 0.5*dt*force*y;
        }
        if (!returned) throw std::runtime_error("first exit missing");
    }
    return count;
}

int main() {
    double eps, dt, j, barrier;
    int phases;
    std::cin >> eps >> dt >> phases;
    std::cout << std::setprecision(17);
    while (std::cin >> j >> barrier) {
        double low = 0;
        double high = std::min(4.0, 0.9*(barrier + 1/R + L/2 - j/(2*L))/eps);
        int nlow = escaping(j, barrier, low, eps, dt, phases);
        int nhigh = escaping(j, barrier, high, eps, dt, phases);
        if (4*nlow <= phases || 4*nhigh > phases) throw std::runtime_error("quartile not bracketed");
        for (int iter = 0; iter < 29; ++iter) {
            const double mid = 0.5*(low + high);
            const int n = escaping(j, barrier, mid, eps, dt, phases);
            if (n > nlow || n < nhigh) throw std::runtime_error("nonmonotone count");
            if (4*n > phases) {low = mid; nlow = n;}
            else {high = mid; nhigh = n;}
        }
        std::cout << low << ' ' << high << ' ' << nlow << ' ' << nhigh << '\n';
    }
}
