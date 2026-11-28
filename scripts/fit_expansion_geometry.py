"""Independent distance test of the pre-specified compact expansion-history pulse."""
from functools import lru_cache
import json

import numpy as np
from scipy.integrate import quad
from scipy.interpolate import CubicSpline
from scipy.linalg import cholesky, solve_triangular
from scipy.optimize import brentq, minimize_scalar

from audit_expansion_history import A1, A2, Background, OUT
from fetch_expansion_geometry import CACHE, verify_inputs

OMEGA_RANGE = (.15,.45)
DELTA_RANGE = (-.03,.03)


def light_cone(bg, delta, z, n=1700):
    """Return H/H0 and H0 D_M/c at measured z, integrating along the actual light cone."""
    nodes = np.concatenate([np.linspace(l,r,max(8,round(n*(r-l))),endpoint=False)
                            for l,r in ((.18,A1),(A1,A2),(A2,1.))]+[[1.]])
    a, h, _, _, _ = bg.quantities(nodes,delta)
    if min(h)<=0 or np.any(np.diff(a)<=0):
        raise ValueError("The scale factor must grow throughout the observed range")
    observed_a = 1/(1+z)
    ref_at_emission = CubicSpline(a,nodes,extrapolate=False)(observed_a)
    integrand = 1/(a*nodes*bg.reference(nodes)[0])
    primitive = CubicSpline(nodes,integrand).antiderivative()
    chi = primitive(1.)-primitive(ref_at_emission)
    return bg.quantities(ref_at_emission,delta)[1], chi


def direct(bg, delta, z):
    emission = brentq(lambda A:bg.quantities(A,delta)[0]-1/(1+z), .18,1.,xtol=1e-15)
    def integrand(A):
        return 1/(bg.quantities(A,delta)[0]*A*bg.reference(A)[0])
    chi = quad(integrand,emission,1.,points=[v for v in (A1,A2) if v>emission],
               epsabs=2e-14,epsrel=2e-13)[0]
    return bg.quantities(emission,delta)[1],chi


def covariance_factor(cov):
    asym = np.max(np.abs(cov-cov.T))
    if asym>4e-8:
        raise ValueError(f"Unexpected covariance asymmetry {asym}")
    return cholesky((cov+cov.T)/2,lower=True), float(asym)


class Distances:
    def __init__(self):
        b = np.genfromtxt(CACHE/'desi_gaussian_bao_ALL_GCcomb_mean.txt', dtype=None,encoding=None)
        self.bz, self.by, self.types = (b[name] for name in b.dtype.names)
        self.bl, self.b_asym = covariance_factor(np.loadtxt(CACHE/'desi_gaussian_bao_ALL_GCcomb_cov.txt'))
        self.bwhite = solve_triangular(self.bl,self.by,lower=True)
        sn = np.genfromtxt(CACHE/'Pantheon+SH0ES.dat', names=True, usecols=(0,2,6,8),dtype=None,encoding=None)
        use = sn['zHD']>.01
        raw = np.loadtxt(CACHE/'Pantheon+SH0ES_STAT+SYS.cov')
        if raw[0]!=len(sn) or len(raw)!=len(sn)**2+1:
            raise ValueError("Pantheon+ covariance dimension mismatch")
        sub = raw[1:].reshape(len(sn),len(sn))[np.ix_(use,use)]
        self.sl, self.s_asym = covariance_factor(sub)
        self.sz, self.hel, self.m = (sn[n][use] for n in ('zHD','zHEL','m_b_corr'))
        self.ids = len(set(sn['CID'][use]))
        self.sone = solve_triangular(self.sl,np.ones(len(self.sz)),lower=True)
        self.snorm = self.sone @ self.sone
        self.all_z = np.r_[self.bz,self.sz]

    @lru_cache(maxsize=4096)
    def calc(self,omega,delta,rolling=0.):
        bg = Background(omega,rolling)
        h,chi = light_cone(bg,delta,self.all_z)
        n = len(self.bz)
        predictions = {'DM_over_rs':chi[:n], 'DH_over_rs':1/h[:n],
                       'DV_over_rs':(self.bz*chi[:n]**2/h[:n])**(1/3)}
        vec = np.array([predictions[key][i] for i,key in enumerate(self.types)])
        bw = solve_triangular(self.bl,vec,lower=True,check_finite=False)
        ruler = (bw @ self.bwhite)/(bw @ bw)
        br = self.bwhite-ruler*bw
        sr = solve_triangular(self.sl,self.m-5*np.log10((1+self.hel)*chi[n:]),lower=True,check_finite=False)
        mag = (sr @ self.sone)/self.snorm
        sr = sr - mag*self.sone
        bao,sn = float(br@br),float(sr@sr)
        return dict(bao=bao,sn=sn,joint=bao+sn,omega=omega,delta=delta,
                    ruler_c_over_H0rd=float(ruler),sn_intercept=float(mag))

    @lru_cache(maxsize=2048)
    def profile(self,probe,delta):
        opt = minimize_scalar(lambda o:self.calc(o,delta)[probe], bounds=OMEGA_RANGE,method='bounded',
                              options={'xatol':1e-9})
        return self.calc(opt.x,delta)


def fit(data,probe):
    pf = lambda d:data.profile(probe,d)[probe]
    grid = np.unique(np.round(np.r_[np.linspace(*DELTA_RANGE,41),np.linspace(-.012,.009,43)],9))
    vals = np.array([pf(d) for d in grid])
    i = np.argmin(vals)
    if i==0 or i==len(grid)-1 or np.any(np.diff(vals[:i+1])>0) or np.any(np.diff(vals[i:])<0):
        raise ArithmeticError(f"Profile requires a different bracketing strategy for {probe}")
    best = minimize_scalar(pf,bounds=(grid[i-1],grid[i+1]),method='bounded',options={'xatol':2e-10})
    bestfit = data.profile(probe,best.x)
    limits = {}
    for threshold in (1.,3.841459):
        def residual(d):
            return pf(d)-best.fun-threshold
        limits[str(threshold)] = [brentq(residual,a,b,xtol=1e-11) if residual(a)*residual(b)<=0 else None
                                  for a,b in [(grid[0],best.x),(best.x,grid[-1])]]
    return dict(fixed_omega_030=[data.calc(.30,d) for d in (-.003,0.,.003)],
                fitted_omega=[data.profile(probe,d) for d in (-.003,0.,.003)],best=bestfit,
                profile_intervals_delta=limits,profile_grid=list(zip(grid,vals-best.fun,strict=True)))


def main():
    verify_inputs()
    data = Distances()
    tests = []
    for delta,omega,k in ((0.,.3,0.),(-.003,.15,0.),(.003,.45,0.),(.03,.3,0.),(-.03,.3,0.),(.00045,.3,.02)):
        bg = Background(omega,k)
        z = np.array([min(data.sz),1/A2-1, .295,.51,.706,.934,1.321,1.484,2.33])
        h,chi = light_cone(bg,delta,z)
        exact = np.array([direct(bg,delta,zi) for zi in z]).T
        tests.append(np.max(np.abs(np.array([h,chi])/exact-1)))
    if max(tests)>5e-9:
        raise ArithmeticError(f"Light cone disagrees with direct quadrature {tests}")
    result = dict(n_bao=len(data.bz),n_lightcurves=len(data.sz),n_supernovae=data.ids,
                  covariance_max_abs_asymmetry=[data.b_asym,data.s_asym],
                  max_relative_light_cone_quadrature_error=float(max(tests)),
                  fits={probe:fit(data,probe) for probe in ('bao','sn','joint')})
    fits=result['fits']
    result['cost_of_requiring_one_shared_omega'] = [
        dict(delta=d,delta_chi2_joint_vs_separate=fits['joint']['fitted_omega'][i]['joint']
             -fits['bao']['fitted_omega'][i]['bao']-fits['sn']['fitted_omega'][i]['sn'])
        for i,d in enumerate((-.003,0.,.003))]
    c = json.loads((OUT/'background.json').read_text())['control_amplitude']
    result['rolling_control_fixed_omega_030'] = [data.calc(.3,d,.02) for d in (-c,0.,c)]
    # Archive a baseline independent of the cosmology fitting code for comparison to the literature.
    for probe in ('bao','sn'):
        row=data.profile(probe,0.)
        fn=lambda o:data.calc(o,0.)[probe]-row[probe]-1.
        result['fits'][probe]['flat_LCDM_omega_profile_1sigma'] = [brentq(fn,.15,row['omega']),brentq(fn,row['omega'],.45)]
    (OUT/'geometry.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    for probe,f in result['fits'].items():
        print(probe, 'baseline Omega',f['fitted_omega'][1]['omega'],'best (delta,Omega)',f['best']['delta'],
              f['best']['omega'],'interval',f['profile_intervals_delta'],
              'chi2 relative to zero', [round(r[probe]-f['fitted_omega'][1][probe],4) for r in f['fitted_omega']])


if __name__=='__main__':
    main()
