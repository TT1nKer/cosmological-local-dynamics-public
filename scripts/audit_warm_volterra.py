"""Independent identities, saved-data checks and adverse-case validation."""
from pathlib import Path
import csv,hashlib,json
import numpy as np
import sympy as sp
from cosmolocal.cold_shells import ShellModel,initial_depth
from cosmolocal.current_reconstruction import affine_sheet_current
ROOT=Path(__file__).resolve().parents[1];OUT=ROOT/'results/warm_volterra'

def read_csv(name):
    with (OUT/name).open() as f:return list(csv.DictReader(f))

def main():
    checks=[]
    def check(x,label):
        if not x:raise AssertionError(label)
        checks.append(label)
    r,R,m,a=sp.symbols('r R m a',positive=True)
    j=m*r-a*r**4
    U=lambda y:j/(2*y*y)-m/y-a*y*y/2
    check(sp.simplify(2*(U(R)-U(r))/(R-r)**2-(m/r-a*(R+r)**2)/R**2)==0,'symbolic secant energy identity')
    L,c,d=sp.symbols('L c d',positive=True)
    Fs=lambda y:j/y**3-m/y**2+a*y
    G=Fs(c+d)-Fs(c)-L*d/(c+d)**2
    expected=12*j/(c+d)**5-6*m/(c+d)**4+4*L/(c+d)**3-6*L*d/(c+d)**4
    check(sp.simplify(sp.diff(G,d,2)-expected)==0,'symbolic signed-force second derivative')
    # Exact affine mass distributions, including a folded stream; no atomic-CDF surrogate.
    ss=np.linspace(0,1,51);rc=.35+.1*ss+.004*np.sin(2*np.pi*ss)
    shift=np.column_stack((.012*np.sin(4*np.pi*ss),-.008*np.cos(6*np.pi*ss),.015*np.sin(8*np.pi*ss)))
    warm=rc[:,None]+shift;weights=np.array([.2,.3,.5]);ee=abs(shift).max()
    lips=.5/np.min(np.diff(rc)/np.diff(ss))
    def cdf(x):
        lo=np.minimum(warm[:-1],warm[1:]);hi=np.maximum(warm[:-1],warm[1:])
        return .5+.5*np.sum(np.diff(ss)[:,None]*weights*np.clip((x-lo)/(hi-lo),0,1))
    for k in range(3):
        residual=np.array([cdf(warm[i,k])-(.5+.5*ss[i])-lips*shift[i,k] for i in range(len(ss))])
        check(np.max(abs(residual))<=lips*ee+1e-13,f'continuous CDF centered residual stream {k}')
    runs=json.loads((OUT/'interval_runs.json').read_text());proof=next(q for q in runs if q['name']=='main_1')
    for q in runs:
        name=q['name']
        if not q['certified_source']:
            check('work_upper' not in q and 'certified_count' not in q,name+' rejects certificate')
            continue
        e=np.array(q['radius_error_by_time_cell']);margin=np.array(q['supersolution_margin_by_time_cell'])
        check(len(e)==q['time_cells'] and len(margin)==len(e),name+' full time partition')
        check(np.all(np.diff(e)>=0) and np.min(margin)>0,name+' nondecreasing strict supersolution')
        check(q['cold_p_lower']>0 and q['support_lower']>.2 and q['support_upper']<.9,name+' order and gap')
        check(q['radial_secant_lower']>0 and q['work_lower']==0,name+' energy and net lower bound')
        check(q['work_upper']==min(q['gross_absolute_energy_work_upper'],q['gross_moment_work_upper']),name+' selects valid smaller bound')
        grid=[x.ravel() for x in np.meshgrid(np.linspace(.22,.72,17),np.linspace(0,1.8,19),np.linspace(.2,1.6,9),indexing='ij')]
        rr,vr,vt=grid
        gg=(vr*vr+vt*vt)/2-rr*rr*vt*vt/(2*.9**2)-initial_depth(rr,.9,ShellModel(kick='.015'))+(.9**2-rr*rr)/2
        check(int(np.sum(gg+q['work_upper']<0))==q['certified_count'],name+' independent tracer count')
    medium=next(q for q in runs if q['name']=='medium_1');precision=next(q for q in runs if q['name']=='precision_192')
    check(medium['certified_count']==precision['certified_count'],'precision preserves count')
    check(abs(medium['work_upper']-precision['work_upper'])<1e-10,'precision preserves work')
    check(abs(medium['radius_error_upper']-precision['radius_error_upper'])<1e-8,'precision preserves envelope')
    check(not json.loads((OUT/'legacy_same_horizon.json').read_text())['certified_source'],'earlier comparison fails at same T and widths')
    controls=json.loads((OUT/'numerical_controls.json').read_text())
    for q in controls:
        name=q['name'];ts=read_csv(name+'_timeseries.csv');tr=read_csv(name+'_tracers.csv')
        check(q['certified_crossings']==0 and q['certified_count']==proof['certified_count'],name+' certified trajectories')
        check(q['all_tracer_crossings']>0,name+' nontrivial escaping control states')
        check(q['gross_work_reference']<proof['work_upper'],name+' gross work below rigorous upper')
        check(q['max_sampled_velocity_difference']<proof['velocity_error_upper'],name+' velocity below upper')
        check(q['max_energy_drift']<1e-7,name+' numerical energy drift')
        for record in ts:
            t=float(record['time']);idx=min(int(t*proof['time_cells']/float(proof['horizon'])),proof['time_cells']-1)
            check(float(record['max_radius_difference'])<=proof['radius_error_by_time_cell'][idx],name+' pointwise envelope '+record['time'])
        check(max(float(v['radial_kinetic']) for v in ts)<proof['radial_kinetic_upper'],name+' kinetic cap control')
        check(all(float(row['max_radius'])<.9 for row in tr if row['certified']=='True'),name+' saved certified maxima')
    flux=json.loads((OUT/'flux_controls.json').read_text())
    for q in flux:
        val=q['reconstructed_work']
        check(0<=val['net_positive']<=val['gross_positive'],q['name']+' net versus gross')
        check(val['gross_positive']<proof['work_upper'],q['name']+' reconstructed gross control')
        check(np.isfinite(q['min_sampled_same_stream_slope']),q['name']+' finite slope diagnostic; folds allowed')
    check(any(q['min_sampled_same_stream_slope']<0 for q in flux),'folded numerical streams retained')
    byname={q['name']:q['reconstructed_work'] for q in flux}
    check(abs(byname['medium']['net_positive']-byname['dt_control']['net_positive'])<1e-8,'net-current time step control')
    check(abs(byname['medium']['net_positive']-byname['time_sampling']['net_positive'])<1e-7,'net-current output sampling control')
    check(abs(byname['fine']['net_positive']-byname['medium']['net_positive'])<2e-6,'net-current joint refinement control')
    for q in json.loads((OUT/'stationary_flux_controls.json').read_text()):
        check(q['net_positive']<1e-12 and q['gross_positive']>.46,f'stationary cancellation {q["radial_cells"]}')
    import mpmath as mp
    mp.mp.dps=80
    analysis=json.loads((OUT/'analysis.json').read_text())
    for q in analysis['absolute_kernel_obstruction']:
        B=mp.mpf(q['cdf_lipschitz'])/mp.mpf('.4')**2
        omega2=mp.mpf('7.71875')+B;omega=mp.sqrt(omega2)
        gap=lambda x:B/mp.tanh(mp.pi*x/(2*omega))-(x*x+omega2)
        check(gap(mp.mpf(q['positive_pole_lower']))>0 and gap(mp.mpf(q['positive_pole_upper']))<0,
              'independent high-precision comparison pole '+str(q['cdf_lipschitz']))
        lam=mp.mpf('2')
        half=mp.quad(lambda t:mp.exp(-lam*t)*mp.sin(omega*t)/omega,[0,mp.pi/omega])
        transform=half/(1-mp.exp(-lam*mp.pi/omega))
        check(abs(transform-1/mp.tanh(mp.pi*lam/(2*omega))/(lam*lam+omega2))<mp.mpf('1e-60'),
              'independent half-period Laplace integral '+str(q['cdf_lipschitz']))
    receipt=json.loads((OUT/'execution_receipt.json').read_text())
    first=json.loads((OUT/'execution_first_receipt.json').read_text())
    check(first['output_sha256']==receipt['output_sha256'],'full reproduction preserves all scientific output hashes')
    check(hashlib.sha256((OUT/'exploration/run_warm_volterra_initial.py.txt').read_bytes()).hexdigest()
          ==first['source_sha256']['scripts/run_warm_volterra.py'],'initial runner source snapshot retained')
    for p,h in receipt['source_sha256'].items():check(hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==h,'source hash '+p)
    for p,h in receipt['output_sha256'].items():check(hashlib.sha256((OUT/p).read_bytes()).hexdigest()==h,'output hash '+p)
    receipt=json.loads((OUT/'analysis_receipt.json').read_text())
    check(hashlib.sha256((ROOT/'results/warm_shell_enclosure/interval_runs.json').read_bytes()).hexdigest()
          ==receipt['prior_input_sha256'],'matched-horizon prior input hash')
    check(hashlib.sha256((ROOT/'scripts/analyze_warm_volterra.py').read_bytes()).hexdigest()==receipt['source_sha256'],'analysis source hash')
    for p,h in receipt['input_sha256'].items():check(hashlib.sha256((OUT/p).read_bytes()).hexdigest()==h,'analysis input '+p)
    for p,h in receipt['output_sha256'].items():check(hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==h,'analysis output '+p)
    result=dict(passed=len(checks),checks=checks,scope='Independent identities and saved-data consistency; not external mathematical peer review.')
    (OUT/'audit.json').write_text(json.dumps(result,indent=2)+'\n');print('passed',len(checks),'checks')

if __name__=='__main__':main()
