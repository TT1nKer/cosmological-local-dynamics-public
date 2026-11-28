// Spherical mean-field source with a quadrature in initial radial velocity.
// Each velocity node carries a continuous radial mass profile. Different streams
// freely interpenetrate; the force always uses the sum of their actual masses.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

constexpr double R = 0.4, K = 1.0/(R*R*R);

// Cubic Hermite interpolation. Slopes are scaled to the length of this interval.
inline double hermite(double a, double b, double da, double db, double t) {
    double delta=b-a;
    return a+t*(da+t*(3*delta-2*da-db+t*(da+db-2*delta)));
}

int main(int argc, char** argv) {
    if (argc < 2 || argc > 3) return 2;
    const bool delayed = argc == 3 && std::string(argv[2]) == "--delayed-impulse";
    const bool noncircular_start = delayed || (argc == 3 && std::string(argv[2]) == "--initial-stretch");
    if (argc == 3 && !noncircular_start) return 2;
    int cells, streams, stride, lo1, hi1, lo2, hi2, direct;
    double dt, eta, eps;
    // Force routes: 0 reference-sheet mesh, 1 pairwise inverse, 2 common mesh,
    // 3 conservative piecewise-linear mass cells (including folded sheets).
    std::cin >> cells >> streams >> stride >> lo1 >> hi1 >> lo2 >> hi2 >> dt >> eta >> eps >> direct;
    int n = cells+1, length = n*streams;
    std::vector<double> weight(streams), label(n), k(n), radial_density(n), angular_correction(length);
    std::vector<double> h(length), rate(length), pos(length), acc(length), mass_ratio(n), stream_mass(length), slope(length), inverse_slope(length), direct_mass(length);
    for (double& w : weight) std::cin >> w;
    for (double& dj : angular_correction) std::cin >> dj;
    for (double& v : rate) std::cin >> v; // q_t(0), q = r/a.
    if (noncircular_start) for (double& x : h) std::cin >> x;
    int burn_steps=0;
    std::vector<double> impulse_rate(n), impulse_slope(n);
    if (delayed) {
        std::cin >> burn_steps;
        for (double& x : impulse_rate) std::cin >> x;
        for (int i=0;i<n;++i) {
            int l=std::max(i-1,0), u=std::min(cells,i+1);
            impulse_slope[i]=(impulse_rate[u]-impulse_rate[l])/(u-l);
        }
    }
    if (!std::cin || burn_steps<0 || cells < 4 || !(dt>0 && eps>0)) return 2;
    std::ofstream out(argv[1], std::ios::binary);
    if (!out) return 2;
    const double dr = R/cells;
    for (int i=0; i<n; ++i) {
        label[i] = R*i/cells;
        double u = label[i]*label[i]/(R*R);
        k[i] = K*(1+eta*(1-u));
        radial_density[i] = K*label[i]*label[i]*(3*(1+eta)-5*eta*u);
    }
    double min_spacing=1, max_residual=0, initial_energy=0, energy_change=0;
    double peak_mass_offset=0, initial_vr2=0, max_vr2_change=0;
    int max_folded_cells=0;
    double mass_before_kick=0;
    std::vector<double> packet(n);
    for (int step=0; step<=burn_steps+hi2*stride; ++step) {
        std::fill(mass_ratio.begin(), mass_ratio.end(), 0);
        int folded_cells=0;
        for (int j=0; j<streams; ++j) {
            int base = j*n;
            for (int i=0; i<n; ++i) {
                pos[base+i] = label[i]*(1+h[base+i]);
                if (i) {
                    double spacing=(pos[base+i]-pos[base+i-1])/dr;
                    min_spacing=std::min(min_spacing,spacing);
                    if (spacing<=0) ++folded_cells;
                }
            }
            if (direct==3) {
                // For a folded piecewise-linear r(a), sum the signed inverse
                // branches of M0(a). At interior r their signed degree is one.
                // Each element contributes on [its lower radius, its upper).
                mass_ratio[0]+=weight[j]*(k[0]/std::pow(1+h[base],3)-k[0]);
                for (int i=0;i<cells;++i) {
                    double x0=pos[base+i], x1=pos[base+i+1];
                    if (!(x0>=0 && x0<=R+1e-13 && x1>=0 && x1<=R+1e-13))
                        throw std::runtime_error("source left the fixed edge");
                    if (x0==x1) continue;
                    auto lower_index=[&](double r) {
                        int n0=std::clamp(int(r/dr),0,cells);
                        while (n0>0 && label[n0-1]>=r) --n0;
                        while (n0<cells && label[n0]<r) ++n0;
                        return n0;
                    };
                    int first=std::max(1, lower_index(std::min(x0,x1)));
                    int past=std::min(cells, lower_index(std::max(x0,x1)));
                    double sign=x1>x0 ? 1 : -1;
                    for (int t=first;t<past;++t) {
                        double r=label[t], f=(r-x0)/(x1-x0);
                        double delta=-((1-f)*label[i]*h[base+i]+f*label[i+1]*h[base+i+1])/r;
                        double b=1+delta, b2=b*b, p3=b2+b+1;
                        double p5=b2*b*(b+1)+p3;
                        mass_ratio[t]+=sign*weight[j]*K*delta*((1+eta)*p3-eta*r*r/(R*R)*p5);
                    }
                }
                continue;
            }
            if (!(min_spacing>0)) throw std::runtime_error("a velocity sheet folded at step "+std::to_string(step));
            for (int i=0; i<n; ++i) {
                int l=base+std::max(0,i-1), u=base+std::min(cells,i+1);
                inverse_slope[base+i]=(h[u]-h[l])/(pos[u]-pos[l]);
            }
            int left=0;
            for (int i=0; i<n; ++i) {
                while (left+1 < cells && pos[base+left+1] < label[i]) ++left;
                double f = (label[i]-pos[base+left])/(pos[base+left+1]-pos[base+left]);
                double width=pos[base+left+1]-pos[base+left];
                double stretch=hermite(h[base+left],h[base+left+1],inverse_slope[base+left]*width,
                                       inverse_slope[base+left+1]*width,f);
                // label/r = 1/(1+stretch). Use factored differences of powers.
                double b=1/(1+stretch), b2=b*b, p3=b2+b+1, p5=b2*b*(b+1)+p3;
                stream_mass[base+i] = K*(-stretch*b)*((1+eta)*p3-eta*label[i]*label[i]/(R*R)*p5);
                mass_ratio[i] += weight[j]*stream_mass[base+i];
            }
        }
        max_folded_cells=std::max(max_folded_cells,folded_cells);
        if (direct==1) {
            // Independent force route: invert each source sheet at the actual
            // target radius, without depositing or interpolating a force mesh.
            std::fill(direct_mass.begin(), direct_mass.end(), 0);
            for (int j=0; j<streams; ++j) for (int l=0; l<streams; ++l) {
                if (l==j) continue;
                int base=j*n, other=l*n, left=0;
                for (int i=0; i<n; ++i) {
                    double r=pos[base+i];
                    while (left+1<cells && pos[other+left+1]<r) ++left;
                    int s=other+left;
                    double width=pos[s+1]-pos[s];
                    double stretch=hermite(h[s],h[s+1],inverse_slope[s]*width,
                                  inverse_slope[s+1]*width,(r-pos[s])/width);
                    double b=1/(1+stretch), b2=b*b, p3=b2+b+1, p5=b2*b*(b+1)+p3;
                    direct_mass[base+i]+=weight[l]*K*(-stretch*b)*((1+eta)*p3-eta*r*r/(R*R)*p5);
                }
            }
        }
        for (int j=0; j<streams; ++j) {
            int base=j*n;
            // The stream's own enclosed mass at its label is known exactly.
            // Interpolate the difference between the true total and this stream
            // evaluated as if it carried the full mass. It is zero in the cold limit.
            for (int i=0;i<n;++i) stream_mass[base+i]=(direct>=2 ? mass_ratio[i] : mass_ratio[i]-stream_mass[base+i]);
            for (int i=0;i<n;++i) {
                int l=std::max(0,i-1), u=std::min(cells,i+1);
                slope[base+i]=(stream_mass[base+u]-stream_mass[base+l])/(u-l);
            }
            for (int i=0; i<n; ++i) {
                int idx=base+i;
                double x=pos[idx]/dr;
                int left=std::clamp(static_cast<int>(x),0,cells-1);
                double field=hermite(stream_mass[base+left],stream_mass[base+left+1],
                                     slope[base+left],slope[base+left+1],x-left);
                double q=1+h[idx], q2=q*q;
                acc[idx]=(h[idx]*(q2*q+q2+q+1-k[i])+angular_correction[idx])/(q2*q)-field*q;
                if (direct==1) {
                    double cold=h[idx]*(q2*q+q2+q+1-k[i])/(q2*q);
                    double fixed=-(k[i]-1)*h[idx]*(1+q)*(1+q2)/(q2*q)
                               +K*eta*label[i]*label[i]/(R*R)*h[idx]*(1+q)*q;
                    acc[idx]=weight[j]*cold+(1-weight[j])*fixed-direct_mass[idx]*q
                            + angular_correction[idx]/(q2*q);
                }
                if (direct>=2) {
                    // Shared Eulerian force: the same total M(r) for every stream.
                    // Take the difference from the analytic initial M0 in
                    // factored form. M0 plus that difference equals live M.
                    double fixed=-(k[i]-1)*h[idx]*(1+q)*(1+q2)/(q2*q)
                               +K*eta*label[i]*label[i]/(R*R)*h[idx]*(1+q)*q;
                    acc[idx]=fixed-field*q+angular_correction[idx]/(q2*q);
                }
                if (step) rate[idx] += .5*dt*acc[idx];
            }
        }
        if (delayed && step==burn_steps) {
            for (int i=0;i<n;++i) {
                mass_before_kick=std::max(mass_before_kick,std::abs(mass_ratio[i]*std::pow(label[i],3)));
            }
            for (int idx=0;idx<length;++idx) {
                double x=pos[idx]/dr;
                int left=std::clamp(static_cast<int>(x),0,cells-1);
                rate[idx]+=(1+h[idx])*hermite(impulse_rate[left],impulse_rate[left+1],
                               impulse_slope[left],impulse_slope[left+1],x-left);
            }
        }
        if (step%(128*stride)==0 || step==burn_steps || step==burn_steps+hi2*stride) {
            // E = kinetic + external tide - 1/(2R) - integral M^2/(2r^2) dr.
            double energy=-.5/R, vr2=0;
            for (int i=0; i<n; ++i) {
                double a=label[i], w=dr*((i==0 || i==cells) ? .5 : 1);
                peak_mass_offset=std::max(peak_mass_offset,std::abs(mass_ratio[i]*a*a*a));
                energy-=.5*w*std::pow((k[i]+mass_ratio[i])*a*a,2);
                for (int j=0; j<streams; ++j) {
                    int idx=j*n+i; double q=1+h[idx];
                    vr2+=w*radial_density[i]*weight[j]*a*a*rate[idx]*rate[idx];
                    energy+=.5*w*radial_density[i]*weight[j]*a*a*
                         (rate[idx]*rate[idx]+(k[i]-1+angular_correction[idx])/(q*q)-q*q);
                }
            }
            if (step==0 || step==burn_steps) {initial_energy=energy; initial_vr2=vr2;}
            max_vr2_change=std::max(max_vr2_change,std::abs(vr2-initial_vr2));
            energy_change=std::max(energy_change,std::abs(energy-initial_energy));
            max_residual=std::max(max_residual,std::abs(mass_ratio[cells]*R*R*R));
        }
        if (step>=burn_steps && (step-burn_steps)%stride==0) {
            int frame=(step-burn_steps)/stride;
            if ((lo1<=frame && frame<=hi1) || (lo2<=frame && frame<=hi2)) {
                for (int i=0;i<n;++i) packet[i]=mass_ratio[i]*std::pow(label[i],3)/eps;
                out.write(reinterpret_cast<const char*>(packet.data()),n*sizeof(double));
            }
        }
        if (step<burn_steps+hi2*stride) {
            for (int idx=0; idx<length; ++idx) {
                rate[idx]+=.5*dt*acc[idx];
                h[idx]+=dt*rate[idx];
            }
        }
    }
    if (!out) return 2;
    std::cout << std::setprecision(15) << "{\"min_sheet_jacobian\":" << min_spacing
        << ",\"max_total_mass_residual\":" << max_residual
        << ",\"mass_offset_at_delayed_kick\":" << mass_before_kick
        << ",\"max_folded_cells\":" << max_folded_cells
        << ",\"max_mass_offset_sampled\":" << peak_mass_offset
        << ",\"initial_mean_radial_speed_squared\":" << initial_vr2
        << ",\"max_mean_radial_speed_squared_change_sampled\":" << max_vr2_change
        << ",\"initial_energy\":" << initial_energy << ",\"max_energy_drift\":" << energy_change << "}\n";
}
