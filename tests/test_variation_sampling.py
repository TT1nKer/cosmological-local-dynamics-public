import numpy as np
from scipy.integrate import quad
from scipy.stats import poisson

from cosmolocal.variation_sampling import (
    iid_stationary_kurth, crossing_phases, binned_negative_variation,
    outward_flux, poisson_variation_rate, event_work_per_period,
    continuum_gross_work_per_period, variation_upper_bound,
    orbit_geometry, cic_outward_current, cic_current_variance,
)


def test_crossings_and_binned_counts_against_direct_physical_positions():
    q, v = iid_stationary_kurth(2048, 8101)
    for radius in [.2, .5, .9]:
        out, inside, use = crossing_phases(q, v, radius)
        for theta, direction in [(out, 1), (inside, -1)]:
            x = q[use]*np.cos(theta[:, None])+v[use]*np.sin(theta[:, None])
            velocity = -q[use]*np.sin(theta[:, None])+v[use]*np.cos(theta[:, None])
            assert np.max(abs(np.linalg.norm(x, axis=1)-radius)) < 3e-14
            assert np.all(direction*np.sum(x*velocity, axis=1) > 0)
        for bins in [1, 17, 128]:
            masses = []
            for theta in np.linspace(0, np.pi, bins+1):
                x = q*np.cos(theta)+v*np.sin(theta)
                masses.append(np.mean(np.linalg.norm(x, axis=1) <= radius))
            direct = np.maximum(-np.diff(masses), 0).sum()
            assert binned_negative_variation(out, inside, len(q), bins) == direct
        assert binned_negative_variation(out, inside, len(q), 10**12) == use.mean()


def test_flux_from_independent_conditional_velocity_integral():
    # Reduced speed density is (4/pi)*w^2/sqrt(1-w^2), mu is uniform.
    mean_speed = quad(lambda z: 4/np.pi*np.sin(z)**3, 0, np.pi/2)[0]
    for radius in [.1, .5, .9]:
        flux = 3*radius**2*np.sqrt(1-radius**2)*mean_speed/4
        assert abs(flux-outward_flux(radius)) < 1e-14
    assert abs(quad(lambda r: np.pi*outward_flux(r)/r**2, 0, 1)[0]-np.pi/2) < 1e-12


def test_skellam_expected_positive_part_against_poisson_double_sum():
    radius = .7
    for kappa in [.001, .1, 1., 10., 100.]:
        lam = float(kappa*outward_flux(radius))
        support = np.arange(int(poisson.ppf(1-1e-14, lam))+2)
        pmf = poisson.pmf(support, lam)
        moment = np.sum(np.maximum(support[:, None]-support[None, :], 0)*pmf[:, None]*pmf[None, :])
        assert np.isclose(moment/kappa, poisson_variation_rate(radius, kappa), rtol=2e-11, atol=1e-14)


def test_integrated_work_against_radius_quadrature_of_crossings():
    q, v = iid_stationary_kurth(256, 8102)
    radii = np.linspace(.15, .99, 30001)
    *_, low, high = orbit_geometry(q, v)
    counts = np.mean((low[:, None] < radii)&(radii < high[:, None]), axis=0)
    direct = np.trapezoid(counts/radii**2, radii)
    assert abs(direct-event_work_per_period(q, v, .15, .99)) < 2e-4
    expected = quad(lambda r: np.pi*outward_flux(r)/r**2, .15, .99)[0]
    assert abs(expected-continuum_gross_work_per_period(.15, .99)) < 1e-12


def test_between_snapshot_enclosure_handles_hidden_oscillations_and_errors():
    # Flat endpoint data alone misses every whole sinusoidal excursion.
    for bins in [1, 2, 7, 31, 200]:
        t = np.linspace(0, 2*np.pi, bins+1)
        truth = .5+.1*np.sin(3*t+.2)
        error = .002*np.cos(np.arange(bins+1))
        estimate = truth+error
        bound = variation_upper_bound(t, estimate, abs(error), .9)
        assert bound >= .6-2e-14  # Three complete periods, loss 0.2 each.
    assert variation_upper_bound([0, 1], [.5, .5], 0., 0.) == 0.


def test_cic_current_is_the_derivative_of_actual_repository_mesh():
    from cosmolocal.spherical_vlasov import RadialMassMesh
    q, v = iid_stationary_kurth(4096, 8103)
    weights = np.full(len(q), 1/len(q))
    for radius, h in [(.5, 1/32), (.75, 1/64)]:
        masses = []
        for t in [-1e-8, 1e-8]:
            x = q*np.cos(t)+v*np.sin(t)
            mesh = RadialMassMesh.deposit(np.linalg.norm(x, axis=1), weights, h)
            masses.append(float(mesh.enclosed(radius)))
        derivative = (masses[0]-masses[1])/2e-8
        assert abs(derivative-cic_outward_current(q, v, radius, h)) < 5e-8
        exact = quad(lambda r: 3*r*r*(1-r*r)/4, radius-h/2, radius+h/2)[0]/(len(q)*h*h)
        assert np.isclose(exact, cic_current_variance(radius, h, len(q)), rtol=2e-13)
