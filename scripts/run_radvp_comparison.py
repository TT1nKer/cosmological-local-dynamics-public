"""Matched finite-particle initial data through external and independent fields."""
from pathlib import Path
import sys,json,time,subprocess,csv,hashlib,argparse
import numpy as np
from scipy.integrate import solve_ivp
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'src'))
from cosmolocal.spherical_vlasov import kurth_radial_sample,evolve_spherical
from cosmolocal.model import ConstantTide
parser=argparse.ArgumentParser();parser.add_argument('--origin-fix',action='store_true');parser.add_argument('--cases',nargs='*')
ARGS=parser.parse_args()
BASE=ROOT/'results/kinetic_pilots';OUT=BASE/'origin_fix' if ARGS.origin_fix else BASE
OUT.mkdir(parents=True,exist_ok=True)
EXE=ROOT/'tmp/kinetic'/('radvp_originfix' if ARGS.origin_fix else 'radvp_build')/'radvp_cosmolocal'


def main():
    summary_path=OUT/'radvp_comparison.json'
    summaries=json.loads(summary_path.read_text()) if summary_path.exists() else []
    cases=[('classical',13,.008,.004,1.,.2,1.,0.,0.,7.),
           ('classical_compact',13,.008*.4,.004*.4**1.5,.4,.2/np.sqrt(.4),.4,0.,0.,7*.4**1.5),
           ('lambda_base_coarse',13,.004,.002,.4,np.sqrt(719/15000),.3744,1.,0.,4.),
           ('lambda_base_fine',15,.002,.001,.4,np.sqrt(719/15000),.3744,1.,0.,4.),
           ('lambda_kick_fine',15,.002,.001,.4,np.sqrt(719/15000),.3744,1.,.05,4.)]
    for name,power,dr,dt,R,U,C,alpha,kick,T in cases:
        if ARGS.cases and name not in ARGS.cases:continue
        folder=OUT/name;folder.mkdir(exist_ok=True)
        work=ROOT/'tmp/kinetic/radvp_runs'/('fixed_'+name if ARGS.origin_fix else name);work.mkdir(parents=True,exist_ok=True)
        q,v,w=kurth_radial_sample(power,R0=R,U0=U,C=C,kick=kick)
        r=np.linalg.norm(q,axis=1);vr=np.sum(q*v,axis=1)/r;j=(q[:,0]*v[:,1]-q[:,1]*v[:,0])**2
        initial=work/'initial.txt';np.savetxt(initial,np.column_stack((r,vr,j,w)),fmt='%.17g')
        args=[str(EXE),str(initial),str(T),str(dr),str(dt),str(alpha),str(int(np.ceil(3/(200*dr))))]
        started=time.perf_counter()
        with (folder/'external.log').open('w') as f:external=subprocess.run(args,cwd=work,stdout=f,stderr=subprocess.STDOUT)
        external_time=time.perf_counter()-started
        if external.returncode:raise RuntimeError(f'External code failed {name}: {external.returncode}')
        for filename in ['moments.csv','outGLOBAL_cosmolocal.txt']:
            source=work/filename
            if source.exists():(folder/filename).write_bytes(source.read_bytes())
        final=np.loadtxt(work/'final_particles.txt');np.savez_compressed(folder/'external_final.npz',state=final)
        refsol=solve_ivp(lambda t,z:[z[1],C/z[0]**3-1/z[0]**2+alpha*z[0]],(0,T),[R,U],rtol=2e-12,atol=2e-14,dense_output=True,max_step=.01)
        reference=lambda t:(*refsol.sol(t),C)
        reuse=ARGS.origin_fix and (BASE/name/'independent_moments.csv').exists()
        if reuse:
            previous=next(x for x in json.loads((BASE/'radvp_comparison.json').read_text()) if x['name']==name)
            assert hashlib.sha256(initial.read_bytes()).hexdigest()==previous['initial_sha256']
            history=[{k:float(v) for k,v in row.items()} for row in csv.DictReader((BASE/name/'independent_moments.csv').open())]
            ours=dict(summary=previous['independent'],history=history);own_time=0.
        else:
            start=time.perf_counter();ours=evolve_spherical(q,v,w,T,dt,bg=ConstantTide(alpha),dr=dr,reference=reference,sample_every=max(1,round(.02/dt)))
            own_time=time.perf_counter()-start
            with (folder/'independent_moments.csv').open('w',newline='') as f:
                out=csv.DictWriter(f,fieldnames=list(ours['history'][0]),lineterminator='\n');out.writeheader();out.writerows(ours['history'])
            np.savez_compressed(folder/'independent_final.npz',q=ours['q'],v=ours['v'],weights=w)
        ext=np.genfromtxt(folder/'moments.csv',delimiter=',',names=True)
        # The external observer uses discrete-shell rank energy. The independent
        # summary uses its cell-field self-energy: these are distinct diagnostic
        # discretizations, not a common energy whose difference is an error bound.
        # Author mesh-energy output is separately retained in the external log.
        Rref=refsol.sol(ext['time'])[0]
        own_times=[h['time'] for h in ours['history']];own_scale=[h['moment_scale'] for h in ours['history']]
        Rfinal,Ufinal=refsol.sol(T)
        rr,vrr,jj,ww=final.T
        Sout=rr*rr/Rfinal**2+((Rfinal*vrr-Ufinal*rr)**2+Rfinal**2*jj/(rr*rr))/C
        amp=.5*(Sout+np.sqrt(np.maximum(Sout*Sout-4*jj/C,0)))
        summary=dict(name=name,power=power,seed=7103,particles=len(w),dr=dr,dt=dt,alpha=alpha,kick=kick,horizon=T,
                     origin_mass_fix=ARGS.origin_fix,independent_reused=reuse,
                     initial_scale=R,initial_rate=U,C=C,initial_sha256=hashlib.sha256(initial.read_bytes()).hexdigest(),
                     external_returncode=external.returncode,external_seconds=external_time,independent_seconds=own_time,
                     external_max_scale_error=float(np.max(abs(ext['moment_scale']-Rref))),
                     max_interpolated_scale_difference=float(np.max(abs(ext['moment_scale']-np.interp(ext['time'],own_times,own_scale)))),
                     external_rank_energy_change=float(np.max(abs(ext['total_rank_energy']-ext['total_rank_energy'][0]))),
                     external_final_mass=float(ww.sum()),external_final_support_outside_reference=float(ww[rr>Rfinal].sum()),
                     external_final_invariant_violation_mass=float(ww[amp>=1].sum()),
                     external_largest_radius=float(ext['max_radius'].max()),independent=ours['summary'])
        summaries=[x for x in summaries if x['name']!=name];summaries.append(summary)
        summary_path.write_text(json.dumps(summaries,indent=2)+'\n')
        print(json.dumps(summary),flush=True)


if __name__=='__main__':main()
