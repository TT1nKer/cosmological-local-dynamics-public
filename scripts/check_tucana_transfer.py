"""Vector impulse shooting, an adjoint test, and an independent physical-coordinate replay."""
import ctypes
from functools import partial
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import minimize
from check_passage_forcing import cartesian_segment, independent_tide
from passage_forcing import G,Halo,KPC_OVER_KMS_GYR as UNIT,MEASUREMENTS

OUT=MEASUREMENTS.parent/"tucana_followup"
HALO=Halo("nfw")
DATA=json.loads((MEASUREMENTS/"bounds.json").read_text())["scenarios"]["HST"]["nominal"]
POS=DATA["R_kpc"]*np.array([-DATA["eta"],DATA["sin_angle"],0.])
B=DATA["B_kms"]
SCALE=200.


def compile_flow(directory):
    libpath=Path(directory)/"transfer.so"
    subprocess.run(["c++","-std=c++17","-O3","-fPIC","-shared",str(Path(__file__).with_name("tucana_transfer.cpp")),"-o",str(libpath)],check=True)
    lib=ctypes.CDLL(str(libpath))
    fn=lib.transfer
    fn.argtypes=[np.ctypeslib.ndpointer(np.float64,flags="C_CONTIGUOUS"),ctypes.c_double,ctypes.c_double,ctypes.c_int,*([ctypes.c_double]*4)]
    fn.restype=None
    def flow(state,start,end,step=.08):
        n=max(1,int(np.ceil((end-start)/step)))
        fn(state,start/UNIT,end/UNIT,n,HALO.nfw.scale,G*HALO.nfw.mnorm,.0674,.315)
    return flow


def unpack(z,epochs,dim,flex):
    # The transverse velocity is a nuisance parameter. Time fractions are
    # sorted together with their impulses and the last position is constrained.
    age=z[0]*11
    vel=np.zeros(3)
    vel[0]=B
    vel[1:dim]=SCALE*z[1:dim]
    kicks=np.zeros((len(epochs),3))
    kicks[:,:dim]=z[dim:dim+len(epochs)*dim].reshape(-1,dim)*SCALE
    times=age*(z[-len(epochs):] if flex else np.array(epochs))
    idx=np.argsort(times,kind="stable")
    return age,vel,times[idx],kicks[idx]


def endpoint(z,flow,epochs,dim,flex,step=.08):
    age,vel,times,kicks=unpack(z,epochs,dim,flex)
    state=np.r_[POS,vel]
    start=0.
    for t,dv in zip(times,kicks,strict=True):
        if t>start:flow(state,start,t,step)
        state[3:]+=dv
        start=t
    if age>start:flow(state,start,age,step)
    return state


def search(flow,epochs,dim,flex,seed,previous=None):
    rng=np.random.default_rng(seed)
    count=len(epochs)
    m=dim*(count+1)
    z=np.zeros(m+int(flex)*count)
    z[0]=rng.uniform(.72,1.)
    z[1:dim]=rng.uniform(-.7,.7,dim-1)
    if previous is not None:z[1]=previous
    dv=z[dim:m].reshape(-1,dim)
    weights=rng.dirichlet(np.full(count,1.2))
    dv[:,0]=-rng.uniform(.7,1.3)*weights
    dv[:,1:]=rng.uniform(-.14,.14,(count,dim-1))
    if flex:z[-count:]=epochs
    bounds=[(.1,1.)]+[(-4.,4.)]*(dim-1)+[(-3.,3.)]*(count*dim)+([(0.,1.)]*count if flex else [])
    def taper(v,epsilon):
        d=v[dim:m].reshape(-1,dim)
        return np.sqrt(np.einsum("ij,ij->i",d,d)+epsilon**2)
    def cost(v,epsilon):
        return sum(taper(v,epsilon))
    def gradient(v,epsilon):
        g=np.zeros_like(v)
        g[dim:m]=(v[dim:m].reshape(-1,dim)/taper(v,epsilon)[:,None]).ravel()
        return g
    def margin(v):
        return 1.-np.linalg.norm(endpoint(v,flow,epochs,dim,flex)[:3])/300.
    for eps in (.0003,.0000002):
        fit=minimize(partial(cost,epsilon=eps),z,jac=partial(gradient,epsilon=eps),bounds=bounds,
                     constraints=[dict(type="ineq",fun=margin)],method="SLSQP",
                     options=dict(ftol=1.e-10,maxiter=160))
        z=fit.x
    age,vel,times,kicks=unpack(z,epochs,dim,flex)
    state=endpoint(z,flow,epochs,dim,flex,step=.015)
    reliable=bool(fit.success and abs(np.linalg.norm(state[:3])-300)<.01)
    return dict(seed=seed,success=reliable,solver_status=fit.message,
                age_gyr=age,velocity_kms=vel.tolist(),times_gyr=times.tolist(),kicks_kms=kicks.tolist(),
                total_kms=float(np.linalg.norm(kicks,axis=1).sum()),refined_radius_kpc=float(np.linalg.norm(state[:3])))


def primer(orbit):
    """Magnitude of terminal-radius change per unit local impulse, including the third axis."""
    epoch=orbit["age_gyr"]/UNIT
    tide=independent_tide("lcdm674",epoch)
    v=np.array(orbit["velocity_kms"])+np.sum(orbit["kicks_kms"],axis=0)
    sol=cartesian_segment(np.r_[POS,v],0.,epoch,HALO.gravity,tide)
    q=sol.y[:3,-1]
    def adjoint(s,p):
        rvec=sol.sol(s)[:3];r=np.linalg.norm(rvec);u=rvec/r
        profile=r/HALO.nfw.scale
        g=HALO.gravity(r)
        gp=G*HALO.nfw.mnorm/(HALO.nfw.scale**2*r*(1+profile)**2)-2*g/r
        # Eigenvalues in the radial and tangential directions differ.
        a=tide(s)-g/r
        return np.r_[-a*p[3:]-(g/r-gp)*u*(u@p[3:]),-p[:3]]
    adj=solve_ivp(adjoint,(epoch,0.),np.r_[q/np.linalg.norm(q),np.zeros(3)],method="DOP853",rtol=2e-12,atol=1e-12,dense_output=True)
    if not adj.success:raise ArithmeticError(adj.message)
    years=np.linspace(0.,orbit["age_gyr"],221)
    primer_vec=adj.sol(years/UNIT)[3:].T
    norm=np.linalg.norm(primer_vec,axis=1)/np.linalg.norm(primer_vec[0])
    # Independent central finite differences for oriented impulses at interior times.
    errs=[]
    for t in (.3,2.6,5.5,8.1,10.7):
        s=t/UNIT;z=sol.sol(s);fd=[]
        for axis in np.eye(3):
            radii=[]
            for sign in (-1,1):
                y=z.copy();y[3:]+=sign*.003*axis
                final=cartesian_segment(y,s,epoch,HALO.gravity,tide).y[:3,-1]
                radii.append(np.linalg.norm(final))
            fd.append((radii[1]-radii[0])/.006)
        errs.append(float(np.max(abs(adj.sol(s)[3:]-fd))))
    return dict(sample_gyr=years[::10].tolist(),relative_leverage=norm[::10].tolist(),max_sampled=float(max(norm)),max_slope_per_gyr=float(np.max(np.diff(norm)/np.diff(years))),
                transverse_gradient_at_zero=primer_vec[0,1:].tolist(),max_FD_gradient_error_kpc_per_kms=max(errs),endpoint_radius_kpc=float(np.linalg.norm(q)),present_gradient_kpc_per_kms=primer_vec[0].tolist())


def replay(row, extra=0.):
    age=row["age_gyr"]/UNIT
    tide=independent_tide("lcdm674",age)
    state=np.r_[POS,row["velocity_kms"]];start=0.;smallest=np.linalg.norm(POS)
    for t,dv in zip([*row["times_gyr"],row["age_gyr"]],[*row["kicks_kms"],np.zeros(3)],strict=True):
        s=t/UNIT
        if s>start:
            sol=cartesian_segment(state,start,s,HALO.gravity,tide)
            smallest=min(smallest,float(min(np.linalg.norm(sol.sol(np.linspace(start,s,101))[:3],axis=0))))
            state=sol.y[:,-1].copy()
        state[3:]+=dv
        if t==0 and extra:state[3]-=extra
        start=s
    return dict(radius_kpc=float(np.linalg.norm(state[:3])),min_sampled_radius_kpc=smallest,end_xyz_kpc=state[:3].tolist())


def smooth_witness(row,extra,width_gyr=.0001):
    age=row["age_gyr"]/UNIT
    width=width_gyr/UNIT
    tide=independent_tide("lcdm674",age)
    kick=np.sum(row["kicks_kms"],axis=0)-np.array([extra,0.,0.])
    def rhs(s,z):
        q=z[:3];r=np.linalg.norm(q)
        pulse=np.pi/(2*width)*np.sin(np.pi*s/width)
        return np.r_[z[3:],(tide(s)-HALO.gravity(r)/r)*q+pulse*kick]
    first=solve_ivp(rhs,(0.,width),np.r_[POS,row["velocity_kms"]],method="DOP853",
                    rtol=3e-13,atol=2e-11,max_step=width/20)
    if not first.success:raise ArithmeticError(first.message)
    final=cartesian_segment(first.y[:,-1],width,age,HALO.gravity,tide).y[:3,-1]
    return dict(width_gyr=width_gyr,total_kms=float(np.linalg.norm(kick)),radius_kpc=float(np.linalg.norm(final)))


def main():
    designs=[("today",[0.],2,False,5),("single_free",[.42],3,True,5),("two_free",[.12,.63],3,True,6),
             ("four_grid",[0.,.2,.49,.78],3,False,4),("eight_grid",np.arange(8)/8,2,False,3)]
    rows={}
    with TemporaryDirectory() as d:
        flow=compile_flow(d);previous=None
        for label,epochs,dim,flex,count in designs:
            records=[search(flow,epochs,dim,flex,71+j,previous) for j in range(count)]
            ok=[r for r in records if r["success"]]
            if not ok:raise ArithmeticError(label)
            best=min(ok,key=lambda x:x["total_kms"])
            previous=best["velocity_kms"][1]/SCALE
            rows[label]=dict(dimension=dim,vary_kick_times=flex,attempts=records,best=best,dop853=replay(best))
            print(label,len(ok),best["total_kms"],best["times_gyr"],flush=True)
    base=rows["today"]["best"]
    # A small margin gives a strict hit independent of the optimizer's tolerance.
    extra=.003
    out=dict(cases=rows,primer=primer(base),strict_witness=dict(extra_kms=extra,total_kms=base["total_kms"]+extra,**replay(base,extra)),
             smooth_witness=smooth_witness(base,extra))
    (OUT/"transfer.json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
