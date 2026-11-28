// First variation about known orbits in the analytic stationary potential.
// Enclosed-mass perturbations come from displacements, not by differencing
// two nonlinear source runs. No finite-amplitude perturbed orbit is evolved.
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <vector>

constexpr double R = .4, K = 1 / (R * R * R);
struct Sheet {
  double weight;
  std::vector<double> q, v, jbar, y, u, r, f0, f1, r_initial, q_initial;
  explicit Sheet(int n)
      : q(n), v(n), jbar(n), y(n), u(n), r(n), f0(n), f1(n), r_initial(n),
        q_initial(n) {}
};

int main(int argc, char **argv) {
  if (argc != 2)
    return 2;
  std::ofstream out(argv[1], std::ios::binary);
  int cells, nodes, steps, stride, locked;
  double dt, eta;
  std::cin >> cells >> nodes >> steps >> stride >> dt >> eta >> locked;
  const int n = cells + 1;
  std::vector<double> label(n), H(n), value(n), density(n);
  std::vector<Sheet> sheets(nodes, Sheet(n));
  const double dr = R / cells, A = K * (1 + eta) - 1, B = K * eta / (R * R);
  for (int i = 0; i < n; ++i) {
    label[i] = R * i / cells;
    density[i] = K * (3 * (1 + eta) - 5 * eta * label[i] * label[i] / (R * R));
  }
  for (auto &s : sheets) {
    std::cin >> s.weight;
    for (auto vec : {&s.q, &s.v, &s.jbar, &s.u})
      for (double &x : *vec)
        std::cin >> x;
    s.q_initial = s.q;
    for (int i = 0; i < n; ++i)
      s.r_initial[i] = label[i] * s.q[i];
  }
  if (!std::cin || !out)
    return 2;
  double min_jac = 1;
  for (int step = 0; step <= steps; ++step) {
    std::fill(H.begin(), H.end(), 0);
    for (auto &s : sheets) {
      for (int i = 0; i < n; ++i)
        s.r[i] = label[i] * s.q[i];
      // Locked is a counterfactual: move every orbit in the tidal term,
      // but deposit and sample its gravitational response at its birth radius.
      const auto &r = locked ? s.r_initial : s.r;
      const auto &q = locked ? s.q_initial : s.q;
      for (int i = 0; i < n; ++i) {
        int l = std::max(i - 1, 0), h = std::min(i + 1, cells);
        double jac = (r[h] - r[l]) / (dr * (h - l));
        if (i && r[i] <= r[i - 1]) {
          std::cerr << "background map folded";
          return 3;
        }
        min_jac = std::min(min_jac, jac);
        value[i] = s.weight * density[i] * s.y[i] / (q[i] * q[i] * q[i] * jac);
      }
      int l = 0;
      for (int i = 0; i < n; ++i) {
        while (l + 1 < cells && r[l + 1] < label[i])
          ++l;
        double t = (label[i] - r[l]) / (r[l + 1] - r[l]);
        H[i] += value[l] + t * (value[l + 1] - value[l]);
      }
    }
    if (step % stride == 0)
      out.write(reinterpret_cast<const char *>(H.data()), n * sizeof(double));
    for (auto &s : sheets) {
      for (int i = 0; i < n; ++i) {
        double q = s.q[i], r = s.r[i], q2 = q * q;
        double qr = locked ? s.q_initial[i] : q;
        double grid = (locked ? s.r_initial[i] : r) / dr;
        int l = std::clamp(static_cast<int>(grid), 0, cells - 1);
        double h = H[l] + (grid - l) * (H[l + 1] - H[l]);
        // q=r/a, y=(partial r / partial epsilon)/a.
        double f0 = s.jbar[i] / (q * q2) - (A - B * r * r) * q;
        double f1 =
            (-3 * s.jbar[i] / (q2 * q2) - A + 3 * B * r * r) * s.y[i] + qr * h;
        if (step) {
          s.v[i] += .5 * dt * (s.f0[i] + f0);
          s.u[i] += .5 * dt * (s.f1[i] + f1);
        }
        s.f0[i] = f0;
        s.f1[i] = f1;
        s.q[i] += dt * s.v[i] + .5 * dt * dt * f0;
        s.y[i] += dt * s.u[i] + .5 * dt * dt * f1;
      }
    }
  }
  std::cout << min_jac << "\n";
  return out ? 0 : 4;
}
