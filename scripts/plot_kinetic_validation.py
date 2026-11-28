"""Scientific figures from saved observations; does not rerun trajectories."""
from pathlib import Path
import json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import NullFormatter
ROOT=Path(__file__).resolve().parents[1];OUT=ROOT/'figures'
P=ROOT/'results/kinetic_pilots';D=ROOT/'results/kinetic_diagnostics'
plt.rcParams.update({'font.size':11,'axes.titlesize':10.5,'axes.spines.top':False,'axes.spines.right':False,
                     'figure.constrained_layout.use':True})
read=lambda p:np.genfromtxt(p,delimiter=',',names=True)


def save(fig,name):
    fig.savefig(OUT/f'{name}.png',dpi=220)
    fig.savefig(OUT/f'{name}.svg')
    plt.close(fig)


def main():
    fig,ax=plt.subplots(1,3,figsize=(8.8,3.4))
    p=read(P/'upstream_mass_probe.csv');p=p[p['rho']==1]
    ax[0].loglog(p['dr'],p['computed_first_accel'],'o-',label='Original routine')
    ax[0].loglog(p['dr'],p['exact_first_accel'],'s-',label='Exact / corrected')
    ax[0].set(xlabel='Radial step h',ylabel='Acceleration at r = h',title='A  Origin force')
    ax[0].set_xticks([.005,.01,.02,.04],['.005','.01','.02','.04'])
    ax[0].xaxis.set_minor_formatter(NullFormatter());ax[0].legend(fontsize=9)
    for folder,label,color in [(P,'Original external','#c44e52'),(P/'origin_fix','Corrected external','#4c72b0')]:
        data=read(folder/'lambda_base_fine/moments.csv')
        independent=read(P/'lambda_base_fine/independent_moments.csv')
        reference=np.interp(data['time'],independent['time'],independent['reference_scale'])
        # Interpolating a smooth reference at sparse times has a small O(dt_out^2)
        # error. Use the same high-accuracy analytic reference as the run instead.
        from scipy.integrate import solve_ivp
        sol=solve_ivp(lambda t,z:[z[1],.3744/z[0]**3-1/z[0]**2+z[0]],(0,4),[.4,np.sqrt(719/15000)],
                      method='DOP853',dense_output=True,rtol=2e-13,atol=2e-15,max_step=.01)
        reference=sol.sol(data['time'])[0]
        ax[1].semilogy(data['time'],np.maximum(abs(data['moment_scale']-reference),1e-10),label=label,color=color)
    ax[1].semilogy(independent['time'],np.maximum(abs(independent['scale_error']),1e-10),label='Independent mesh',color='#55a868')
    ax[1].set(xlabel='Time',ylabel='Moment-scale error',title='B  Known-solution error',ylim=(1e-8,.1));ax[1].legend(fontsize=9)
    for folder,label,color in [(P,'Original external','#c44e52'),(P/'origin_fix','Corrected external','#4c72b0')]:
        a=read(folder/'classical/moments.csv');b=read(folder/'classical_compact/moments.csv')
        ax[2].semilogy(a['time'],np.maximum(abs(a['moment_scale']-b['moment_scale']/.4),1e-16),label=label,color=color)
    ax[2].set(xlabel='Unscaled time',ylabel='Normalized disagreement',title='C  Scaling covariance',ylim=(1e-16,.1));ax[2].legend(fontsize=9)
    save(fig,'kinetic_solver_audit')

    fig,ax=plt.subplots(2,2,figsize=(8.5,6.3))
    for name,label in [('base','Unperturbed, N=32768'),('kick','Kick 0.05, N=32768'),
                       ('kick_fine','Kick 0.05, N=65536'),('kick_seed','Kick 0.05, second seed')]:
        z=read(D/name/'budget_diagnostics.csv')
        ax[0,0].plot(z['time'],z['coherent_candidate_mass'],label=label)
    ax[0,0].plot(z['time'],z['variation_candidate_mass'],'k--',label='Variation budget, fine kick')
    ax[0,0].set(xlabel='Time',ylabel='Sampled candidate fraction',title='A  Conditional diagnostics',ylim=(-.02,1.03));ax[0,0].legend(fontsize=8.5)
    for name,label in [('base','Base'),('base_time','Half time step'),('base_space','Half radial step'),('base_sample','Twice particles')]:
        z=read(D/name/'budget_diagnostics.csv');ax[0,1].plot(z['time'],z['erosion_from_origin'],label=label)
    exact=json.loads((D/'exact_uniform_control.json').read_text())['rows']
    ax[0,1].plot([x['time'] for x in exact],[x['erosion_from_origin'] for x in exact],'ko',label='Analytic source, no particle noise',ms=4)
    ax[0,1].set(xlabel='Time',ylabel='Mass-variation cost',title='B  Sensitivity to source sampling');ax[0,1].legend(fontsize=8.5)
    for name,label in [('base_sample','Unperturbed control'),('kick','Kick, standard'),('kick_fine','Kick, refined'),('kick_seed','Kick, second seed')]:
        z=read(D/name/'moments.csv');ax[1,0].plot(z['time'],z['cdf_error'],label=label)
    ax[1,0].set(xlabel='Time',ylabel='CDF distance from reference',title='C  Departure from homology',ylim=(-.0004,.021));ax[1,0].legend(fontsize=8.5,loc='upper right')
    z=json.loads((D/'static_countercontrol.json').read_text())['rows']
    ax[1,1].plot([x['time'] for x in z],[x['static_energy_candidate_mass'] for x in z],'o-',label='Static energy condition')
    ax[1,1].plot([x['time'] for x in z],[x['coherent_candidate_mass'] for x in z],'s-',label='Uniform-reference residual')
    ax[1,1].set(xlabel='Time horizon',ylabel='Candidate mass fraction',title='D  Static Plummer countercontrol',ylim=(-.02,1.03));ax[1,1].legend(fontsize=8.5,loc='center right')
    save(fig,'kinetic_confinement_diagnostics')


if __name__=='__main__':main()
