"""Certify encounter costs uniformly over spherical assembly histories with capped mass."""
import json
from functools import lru_cache

import numpy as np
from flint import arb as A
from scipy.integrate import solve_ivp
from scipy.optimize import minimize

from enclose_tucana_impulse import (X, Y, B, H, OM, G, GUP, SPACING, OUT, lo, hi, down, up,
                                    times, coarse_tube, advance, gupper, preliminary, run)
from enclose_tucana_measurement_errors import boxes
from passage_forcing import FlatLCDM, KPC_OVER_KMS_GYR as UNIT
from tucana_extended_halo import NFW

GEOMETRY = (X, Y, B)
GRID = [(256,6,640), (1152,5,12), (3072,4,4)]
LIMIT = 8000.
BG = FlatLCDM(float(H),float(OM))
POSITION = np.array([float(X.mid()),float(Y.mid())])
NFW_REFERENCE = NFW(3e12,.070,c=7.8)


def point_table(mass):
    gm = G*A(str(mass))
    return np.array([hi(gm/(A(i)/SPACING)**2) for i in range(300*SPACING,5000*SPACING+1)])


def cutoff_scale(gyr):
    om, ol = OM, 1-OM
    phase = (ol/om).sqrt().asinh()
    elapsed = A(str(gyr))/A(".97779222168")
    return ((om/ol).sqrt()*(phase-A(3)*H*ol.sqrt()*elapsed/2).sinh())**(A(2)/3)


@lru_cache(maxsize=4)
def time_grid(steps,horizon_gyr=11.):
    if horizon_gyr==11.:
        return list(times(steps))
    return list(times(steps,cutoff_scale(horizon_gyr)-A("1e-8")))


def static_times(steps):
    dt = A(11)/(A(".97779222168")*steps)
    return [(1.,1.,1.,lo(dt),hi(dt),lo(dt**2/2),hi(dt**2/2))]*steps


def scalar_budgets(table, budgets, delay_gyr=0., geometry=GEOMETRY, steps=3000, recent_cap=0.,static=False,horizon_gyr=11.):
    """Vectorized scalar comparison with no external force in the recent interval."""
    budgets = np.asarray(budgets,dtype=float)
    x0, _, v0 = geometry
    x = np.full(budgets.shape,lo(x0))
    recent = np.broadcast_to(np.asarray(recent_cap,dtype=float),budgets.shape)
    if np.any((recent<0)|(recent>budgets)):
        raise ValueError("The recent budget must be within the total budget")
    p = down(np.full(budgets.shape,lo(v0 if static else v0+H*x0))-recent)
    min_radius = np.full(budgets.shape,np.inf)
    a_cut = 1. if static else hi(cutoff_scale(delay_gyr))
    shifted = False
    if static and horizon_gyr!=11.:
        raise ValueError("The static control is specified for 11 Gyr")
    grid = static_times(steps) if static else time_grid(steps,horizon_gyr)
    for index,(al,au,a3,dl,du,dl2,du2) in enumerate(grid):
        reached = ((index+1)*11>=delay_gyr*steps) if static else al<=a_cut
        if not shifted and reached:
            # Place all allowed helpful weighted impulse at the EARLIER
            # lookback edge, favourable to reaching the plane. Round down.
            p = down(p-up(a_cut*up(budgets-recent)))
            shifted = True
        tube = coarse_tube((x,x),(p,p),up(table[0]*a3),du,al,au)
        min_radius = np.minimum(min_radius,tube[0])
        f = -up(gupper(tube[0],table)*a3)
        x = advance(advance((x,x),(p,p),dl,du),(f,f),dl2,du2)[0]
        p = advance((p,p),(f,f),dl,du)[0]
    assert shifted
    return min_radius


def strongest_scalar(table,delay=0.,geometry=GEOMETRY,static=False,horizon_gyr=11.):
    budgets = np.arange(0.,2401.)
    radii = scalar_budgets(table,budgets,delay,geometry,static=static,horizon_gyr=horizon_gyr)
    assert np.all(np.diff(radii)<=0.000001) and radii[0]>300>=radii[-1]
    i = np.flatnonzero(radii>300)[-1]
    return dict(excluded_kms=int(budgets[i]),lower_plane_kpc=float(radii[i]),
                cutoff_scale=[1.,1.] if static else [lo(cutoff_scale(delay)),hi(cutoff_scale(delay))])


def trial(table,j,floor,geometry=GEOMETRY):
    if j <= floor:
        return dict(budget_kms=j,excluded=True,method="scalar premise")
    return run(float(j), GRID, float(floor), geometry,table=table,transverse_limit=LIMIT)


def orbit(mass,delay,z,comoving=False,extended=False,static=False,horizon_gyr=11.):
    """Independent physical and comoving formulations of a point-member witness."""
    def radial_coefficient(r):
        rr = max(200.,np.linalg.norm(r))
        enclosed = max(mass,NFW_REFERENCE.enclosed(rr)) if extended else mass
        return 4.30091e-6*enclosed/rr**3
    start = np.array([float(B.mid()),z[0]*200.])
    kick = 200.*np.asarray(z[1:])
    if comoving:
        state = np.r_[POSITION,start+(0. if static else float(H))*POSITION,1.]
        def rhs(s,y):
            q,p,a = y[:2],y[2:4],y[4]
            r = a*q
            return np.r_[p/a**2, -a*radial_coefficient(r)*r,
                         0. if static else -float(H)*a*np.sqrt(float(OM)/a**3+1.-float(OM))]
    else:
        state = np.r_[POSITION,start]
        def rhs(s,y):
            r = y[:2]
            tide = 0. if static else BG.at(s)[2]
            return np.r_[y[2:], (tide-radial_coefficient(r))*r]
    begin = 0.
    for stop,apply in ((delay/UNIT,True),(horizon_gyr/UNIT,False)):
        if stop>begin:
            sol = solve_ivp(rhs,(begin,stop),state,method="Radau" if comoving and static else "DOP853",
                            rtol=2e-11 if comoving else 3e-9,atol=1e-9)
            if not sol.success:
                raise RuntimeError(sol.message)
            state = sol.y[:,-1].copy()
        if apply:
            state[2:4] += kick*(state[4] if comoving else 1.)
        begin = stop
    return state[:2]*(state[4] if comoving else 1.)


def witness(mass,delay,scalar,extended=False,static=False,horizon_gyr=11.):
    # Fix the horizon and keep an interior margin. This only provides an upper cost.
    denom = max(0.1,(horizon_gyr-delay)/horizon_gyr)
    z0 = np.array([-.38,-(scalar+30.)/200.,0.])
    def constraint(z):
        return (299.75-np.linalg.norm(orbit(mass,delay,z,extended=extended,static=static,horizon_gyr=horizon_gyr)))/300.
    if delay==0.:
        # A transverse kick is exactly degenerate with the free present transverse speed.
        def expand(z):
            return np.r_[z,0.]
        res = minimize(lambda z:-z[1],z0[:2],constraints=[dict(type="ineq",fun=lambda z:constraint(expand(z)))],
                       bounds=[(-15.,15.),(-20.,0.)],method="SLSQP",options=dict(ftol=3e-10,maxiter=140))
        z = expand(res.x)
    else:
        res = minimize(lambda z:np.linalg.norm(z[1:]),z0,constraints=[dict(type="ineq",fun=constraint)],
                       bounds=[(-10./denom,10./denom)]*3,method="SLSQP",options=dict(ftol=3e-10,maxiter=140))
        z = res.x
    xyz = orbit(mass,delay,z,extended=extended,static=static,horizon_gyr=horizon_gyr)
    ab = orbit(mass,delay,z,comoving=True,extended=extended,static=static,horizon_gyr=horizon_gyr)
    if not res.success or np.linalg.norm(ab)>=300. or np.linalg.norm(xyz-ab)>0.02:
        raise ArithmeticError((mass,delay,res.message,xyz,ab))
    return dict(epoch_gyr=delay,age_gyr=horizon_gyr,free_transverse_kms=200*z[0],kick_xy_kms=(200*z[1:]).tolist(),
                total_kms=200*np.linalg.norm(z[1:]),proper_endpoint_kpc=xyz.tolist(),
                comoving_replay_proper_endpoint_kpc=ab.tolist(),replay_radius_kpc=float(np.linalg.norm(ab)))


def main():
    mass_results = []
    for trillion in (2,4,6):
        mass = trillion*1e12
        table = point_table(mass)
        scalar = strongest_scalar(table)
        floor = scalar["excluded_kms"]
        # All conclusions come from exclusions, not the failure to exclude the next grid value.
        spec = 130 if trillion==4 else 100 if trillion==6 else 150
        example = witness(mass,0.,floor)
        scanned = sorted({spec,*range(floor+4,int(example["total_kms"])+1,4)})
        premise = preliminary(float(floor),GEOMETRY,max(scanned),table=table,transverse_limit=LIMIT)
        cases = []
        for j in scanned:
            rec = trial(table,j,floor)
            cases.append(rec)
            if not rec["excluded"]:
                break
        if not any(v["budget_kms"]==spec for v in cases):
            cases.append(trial(table,spec,floor))
        lower = max([floor]+[r["budget_kms"] for r in cases if r["excluded"]])
        assert lower < example["total_kms"]
        old = []
        for delay in (5.,8.):
            bound = strongest_scalar(table,delay)
            weighted = lo(A(str(lower))/cutoff_scale(delay))
            wr = witness(mass,delay,bound["excluded_kms"])
            assert max(weighted,bound["excluded_kms"])<wr["total_kms"]
            old.append(dict(delay_gyr=delay,scalar=bound,weighted_floor_kms=weighted,witness=wr))
        mass_results.append(dict(ceiling_trillion_msun=trillion,scalar=scalar,premise=premise,
                                 grid=cases,excluded_kms=lower,witness=example,delayed=old,
                                 registered_threshold_kms=spec,
                                 threshold_excluded=any(r["excluded"] and r["budget_kms"]>=spec for r in cases)))
        print("MASS",trillion,lower,example["total_kms"],[(r["scalar"]["excluded_kms"],r["witness"]["total_kms"]) for r in old],flush=True)
    coverage, geometry = boxes()
    table = point_table(4e12)
    errors = []
    for geom,distance in geometry:
        # A floor certified separately for each distance slice. Do not overspend
        # verification effort on an input interval for which the scalar test suffices.
        rad = scalar_budgets(table,[0.,20.,40.,50.,60.],geometry=geom)
        proved = [j for j,r in zip((0,20,40,50,60),rad,strict=True) if r>300.]
        floor = max(proved) if proved else 0
        premise = preliminary(float(floor),geom,max(60,floor),table=table,transverse_limit=LIMIT)
        grid = [trial(table,j,floor,geom) for j in (40,50,60)]
        delayed = {str(d):strongest_scalar(table,d,geom) for d in (0.,5.,8.)}
        errors.append(dict(distance_kpc=distance,scalar_floor_kms=floor,grid=grid,premise=premise,
                           scalar_by_delay=delayed))
    mixture = []
    for delay in (5.,8.):
        for total in (200,250,300):
            recent = np.arange(total+1,dtype=float)
            rad = scalar_budgets(table,np.full(len(recent),float(total)),delay,recent_cap=recent)
            assert np.all(np.diff(rad)<=1e-6)
            rejected = np.flatnonzero(rad>300.)
            mixture.append(dict(delay_gyr=delay,total_budget_kms=total,
                                recent_budget_excluded_kms=int(rejected[-1]) if len(rejected) else None,
                                lower_plane_kpc=float(rad[rejected[-1]]) if len(rejected) else None))
    # Apply the timing comparison to the old extended NFW force for comparison.
    nfw = [dict(delay_gyr=d,scalar=strongest_scalar(GUP,d),weighted_floor_kms=lo(A(144)/cutoff_scale(d))) for d in (5.,8.)]
    out = dict(protocol_commit="9881e32",aperture_kpc=300.,horizon_gyr=11.,mass_cases=mass_results,
               simultaneous_errors=dict(coverage_lower=lo(coverage),mass_ceiling_trillion_msun=4,cells=errors,
                   excluded_kms=max(j for j in (0,40,50,60) if j==0 or all(any(r["excluded"] and r["budget_kms"]>=j for r in e["grid"]) for e in errors))),
               error_propagated_scalar_floors_kms={str(d):min(row["scalar_by_delay"][str(d)]["excluded_kms"] for row in errors) for d in (0.,5.,8.)},
               nominal_recent_share=mixture,extended_nfw_delayed=nfw)
    (OUT/"mass_envelopes.json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
