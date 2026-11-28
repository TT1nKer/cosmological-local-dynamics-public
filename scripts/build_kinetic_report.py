"""Build the reviewable technical report from archived results (ReportLab)."""
from pathlib import Path
import json
from xml.sax.saxutils import escape
from reportlab.pdfgen.canvas import Canvas
from reportlab.platypus import SimpleDocTemplate,Paragraph,Spacer,PageBreak,Image,Table,TableStyle
from reportlab.lib.styles import ParagraphStyle
from reportlab.lib import colors
from reportlab.lib.enums import TA_CENTER
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.pagesizes import A4
import os

ROOT=Path(__file__).resolve().parents[1];OUT=ROOT/'output/pdf';OUT.mkdir(parents=True,exist_ok=True)
for face,file in [('Body','NotoSerif-Regular'),('Body-Bold','NotoSerif-Bold'),('Body-Italic','NotoSerif-Italic'),('Sans','NotoSans-Regular'),('Sans-Bold','NotoSans-Bold')]:
    pdfmetrics.registerFont(TTFont(face,f'/usr/share/fonts/noto/{file}.ttf'))
pdfmetrics.registerFontFamily('Body',normal='Body',bold='Body-Bold',italic='Body-Italic')
pdfmetrics.registerFontFamily('Sans',normal='Sans',bold='Sans-Bold')
math_candidates=list(Path('/usr/lib').glob('python*/site-packages/matplotlib/mpl-data/fonts/ttf/DejaVuSans.ttf'))
math_path=os.environ.get('COSMO_MATH_FONT') or (str(math_candidates[0]) if math_candidates else None)
if math_path is None:raise RuntimeError('Set COSMO_MATH_FONT to a DejaVuSans.ttf path.')
pdfmetrics.registerFont(TTFont('Math',math_path))
pdfmetrics.registerFontFamily('Math',normal='Math',bold='Math',italic='Math')
navy=colors.HexColor('#17384f');gray=colors.HexColor('#53616b')
styles={
 'body':ParagraphStyle('body',fontName='Body',fontSize=9.3,leading=13.4,spaceAfter=8),
 'small':ParagraphStyle('small',fontName='Body',fontSize=8,leading=11,spaceAfter=6),
 'title':ParagraphStyle('title',fontName='Sans-Bold',fontSize=23,leading=29,textColor=navy,spaceAfter=16),
 'subtitle':ParagraphStyle('subtitle',fontName='Sans',fontSize=12,leading=17,textColor=gray,spaceAfter=16),
 'head':ParagraphStyle('head',fontName='Sans-Bold',fontSize=16,leading=21,textColor=navy,spaceAfter=13),
 'sub':ParagraphStyle('sub',fontName='Sans-Bold',fontSize=10.2,leading=14,textColor=navy,spaceBefore=7,spaceAfter=7),
 'eq':ParagraphStyle('eq',fontName='Body',fontSize=10,leading=15,alignment=TA_CENTER,spaceBefore=4,spaceAfter=10),
 'cell':ParagraphStyle('cell',fontName='Sans',fontSize=7.5,leading=10),
}
story=[]
def p(text,style='body'):
    # ReportLab otherwise silently drops unsupported mathematical glyphs.
    cmap=pdfmetrics.getFont(styles[style].fontName).face.charWidths
    for ch in sorted(set(text)):
        if ord(ch)>127 and ord(ch) not in cmap:
            if ord(ch) not in pdfmetrics.getFont('Math').face.charWidths:
                raise ValueError(f'Missing glyph {ch!r}')
            text=text.replace(ch,f'<font name="Math">{ch}</font>')
    story.append(Paragraph(text,styles[style]))
def eq(text):p(text,'eq')
def head(text):p(text,'head')
def page():story.append(PageBreak())
def table(rows,widths):
    vals=[[Paragraph(str(c),styles['cell']) for c in row] for row in rows]
    t=Table(vals,colWidths=widths,repeatRows=1,hAlign='LEFT')
    t.setStyle(TableStyle([('BACKGROUND',(0,0),(-1,0),colors.HexColor('#e9f0f4')),
                          ('LINEBELOW',(0,0),(-1,0),.7,navy),('LINEBELOW',(0,-1),(-1,-1),.5,gray),
                          ('VALIGN',(0,0),(-1,-1),'TOP'),('TOPPADDING',(0,0),(-1,-1),6),('BOTTOMPADDING',(0,0),(-1,-1),6)]))
    story.extend([t,Spacer(1,10)])
def fig(name,width,height):story.append(Image(str(ROOT/'figures'/name),width=width,height=height))
def sci(x):return f'{x:.2e}'

data={x['name']:x for x in json.loads((ROOT/'results/kinetic_diagnostics/summary.json').read_text())}
original={x['name']:x for x in json.loads((ROOT/'results/kinetic_pilots/radvp_comparison.json').read_text())}
fixed={x['name']:x for x in json.loads((ROOT/'results/kinetic_pilots/origin_fix/radvp_comparison.json').read_text())}
unit=json.loads((ROOT/'results/kinetic_pilots/unit_rescaling.json').read_text())
control=json.loads((ROOT/'results/kinetic_diagnostics/exact_uniform_control.json').read_text())
stat=json.loads((ROOT/'results/kinetic_diagnostics/static_countercontrol.json').read_text())

p('RESEARCH TECHNICAL REPORT  |  7 NOVEMBER 2026','small')
p('Confinement diagnostics for breathing gravitating spheres','title')
p('Collective phase, source discretization and a radial mass-quadrature defect','subtitle')
p('Autonomous research record prepared for user review. Numerical and analytical work is archived in the accompanying repository. This is an unsubmitted technical report; it does not claim a new cosmological force or an observed astrophysical effect.','small')
p('Abstract','sub')
p('We examine whether local confinement can be diagnosed without discarding the collective motion of a self-gravitating source. An established compact Vlasov-Poisson scaling family provides an exact counterexample to the necessity of a finite enclosed-mass variation budget: it remains confined while that budget diverges. A phase-amplitude transformation gives a conditional residual-force criterion with zero cost on the coherent family. Self-consistent radial particle-mesh experiments then test its finite-time usefulness after a canonical nonhomologous kick. Both favorable and unfavorable controls are retained.')
p('Independent validation uncovers a separate, directly reproducible defect in the first radial mass value of the public radVP implementation. Two missing radius factors produce an O(1) first-node force error and violate Newtonian scaling covariance. A one-line correction restores the exact constant-density boundary mass to floating-point precision, restores scaling covariance, and greatly improves the known-solution trajectories at the tested resolutions. This result is isolated from the cosmological force addition and is not an assessment of all published high-resolution simulations.')
p('Reviewable conclusions','sub')
table([
 ['Conclusion','Evidence and scope'],
 ['Origin quadrature defect','Actual upstream C++ routine, exact algebra, paired trajectories and scaling symmetry. Verified for the pinned source revision.'],
 ['Information lost by variation budgets','An exact self-consistent periodic example; all-future confinement does not imply a finite variation budget.'],
 ['Residual-based confinement','A conditional theorem using established norm comparison; finite-step kinetic candidates are empirical diagnostics.'],
 ['No universal method dominance','A static nonuniform source defeats the selected uniform-reference bound while its energy condition remains informative.'],
],[145,345])
p('The report distinguishes established results, derivations, executed experiments and interpretation. Originality of a broader methods contribution remains unproved. The source-code defect is a concrete finding, with no claim that it has never been noticed privately.','small')

page();head('1. Physical setting and exact obstruction')
p('For a spherical local mass excess in the weak-field model, use physical coordinates and absorb G into the units. The central cosmological tide is α(t); α=1 denotes the positive constant-Λ benchmark. The characteristic equation is')
eq("q'' = [α(t) - m(t,r)/r<super>3</super>]q, &nbsp; r = |q|.")
p('This is a Newtonian mean-field model with a declared homogeneous tide. It is not a numerical solution of the Einstein-Vlasov equations. In the project units, a reference mass of 10<super>12</super> solar masses gives a length about 1.114 Mpc and a time about 17.53 Gyr; these are illustrative conversions, not an observational population model [1].')
p('The known Kurth family [2], and its already published linear-focusing and positive-Λ variants [3,4], have uniform density on a ball of radius R and compact phase-space support. Their scale obeys')
eq("R'' = C/R<super>3</super> - M/R<super>2</super> + αR, &nbsp; C &gt; 0.")
p('For M=1, R(0)=2/5, C=234/625, R′(0)<super>2</super>=719/15000 and α=1, the scale oscillates between 0.3457129607 and 0.48 with period 1.97167528. The scalar energy is')
eq('e = R′<super>2</super>/2 + C/(2R<super>2</super>) - M/R - αR<super>2</super>/2.')
p('The potential values at R=0.3 and 0.6 both exceed the initial energy. Exact rational arithmetic gives a minimum margin 1781/30000. This confines the scale, and the phase support confines every characteristic, for all future time. The earlier repository derivation also treats the declared monotone LCDM tide; the present kinetic experiments use constant α only.')
p('An enclosed-mass variation method replaces the actual redistribution history by its negative variation at each fixed physical radius. For b greater than every attained scale, one full expansion from R<sub>min</sub> to R<sub>max</sub> adds')
eq('W<sub>cycle</sub> = (3M/2)(1/R<sub>min</sub> - 1/R<sub>max</sub>) = 1.2138596044.')
p('Consequently the all-future variation cost is infinite, although every particle stays confined. This refutes necessity of a finite budget, not the correctness of any sufficient condition whose premises include one. It also shows why repeatedly refining a variation-only condition cannot recover this exact coherent history.')
p('Removing particle sampling entirely confirms the finite-time comparison. Analytic uniform-ball potential differences, evaluated at high-accuracy scale extrema, give W(0,0.6)=2.53985368 at t=4. On the same 32,768 initial states and 80 inner barriers used below, variation candidates fall from 100% initially to 3.26% at t=2 and zero at t=4. The exact coherent amplitudes remain below one for all states. The 80-barrier comparison is not an optimization over every possible barrier.','small')

page();head('2. Conditional phase-amplitude theorem')
p('Let R&gt;0 solve the reference scale equation on [0,T], and let the actual central force be continuous on the annulus of interest. Define')
eq('X=q/R, &nbsp; V=(Rv-R′q)/√C, &nbsp; ω=√C/R<super>2</super>,')
eq('σ(t,r) = R<super>2</super>/√C [M/R<super>3</super> - m(t,r)/r<super>3</super>].')
p('Direct differentiation gives X′=ωV and V′=(-ω+σ)X. The normalized area ℓ=|X∧V|=|q∧v|/√C is constant. Let A be the largest singular value of B=[X,V]. With S=|X|<super>2</super>+|V|<super>2</super>,')
eq('A<super>2</super> = (S + √(S<super>2</super>-4ℓ<super>2</super>))/2.')
p('<b>Proposition.</b> Choose 0&lt;a&lt;1. Suppose |σ(t,r)|≤s<sub>a</sub>(t) whenever aR(t)≤r≤R(t), and s<sub>a</sub> is integrable. If ℓ≥a, A(0)&lt;1, and')
eq('A(0) exp[½ ∫<sub>0</sub><super>T</super> s<sub>a</sub>(t)dt] &lt; 1,')
p('then aR(t)&lt;r(t)&lt;R(t) for every t in [0,T]. A known upper bound R≤b therefore confines the characteristic inside b. The conclusion extends to all future time only if its hypotheses hold on that entire domain.')
p('<b>Proof.</b> The matrix equation is B′=BK with K having rows (0,-ω+σ) and (ω,0). Its symmetric part has eigenvalues ±|σ|/2. For each fixed unit vector y, differentiating |B<super>T</super>y|<super>2</super>, integrating the resulting differential inequality and taking the supremum gives A(t)≤A(0) exp(½∫|σ|dt). This argument does not require differentiable singular vectors.')
p('The smaller singular value is ℓ/A, hence ℓ/A≤|X|≤A. Initially a&lt;|X|&lt;1. Until a hypothetical first exit, the envelope applies and the strict budget gives A&lt;1. Then |X|&lt;1 and |X|≥ℓ/A&gt;ℓ≥a, contradicting either boundary exit. Continuation proves the claim. The radial case ℓ=0 is outside this annular statement.')
p('What this does and does not add','sub')
p('The normalization is part of established Courant-Snyder / phase-amplitude theory [5]. The growth estimate is standard logarithmic-norm comparison [6]. The useful specialization is a central-force annular bound whose residual vanishes on the coherent reference. It does not prove nonlinear stability of the Kurth distribution or produce an all-future residual envelope from finite observations.')
p('More general periodic weak solutions with uniform density already appear in Kunze and Ortega [7]. Neither pulsation nor an infinite-dimensional family of uniform-density kinetic states is claimed as a discovery here.','small')

page();head('3. Isolating a radial quadrature defect')
p('The external validation uses Christopher Straub’s public radVP solver [8,9], pinned at revision d748d5c74b0cba221768214a794ba1b9fc18629d. A transparent adapter supplies common initial particles, sets one thread, adds a constant tide at two force entry points and records moments. The author’s density deposition and RK4 evolution are retained. Original and corrected source hashes and patches are archived.')
p('A separate minimal executable calls the actual unmodified Fields::compmass routine on a prescribed density grid. It uses no particles, no time integrator, no cosmological adapter and no added tide. For grid spacing h, r<sub>1</sub>=h, r<sub>2</sub>=2h and constant central density ρ, the first mass returned by the pinned source is')
eq('m<sub>1,code</sub> = 5πρh<super>2</super>/3, &nbsp; m<sub>1,exact</sub> = 4πρh<super>3</super>/3.')
p('The two terms in the boundary initializer each omit one radius factor. Their ratio to the correct mass is 5/(4h). At the first node the computed acceleration is 5πρ/3, independent of h; the exact acceleration is 4πρh/3 and tends to zero. Eight direct C++ cases use h=0.04, 0.02, 0.01, 0.005 and ρ=1,3. The corresponding mass ratios are 31.25, 62.5, 125 and 250.')
p('Adding the missing radius factors gives')
eq('m<sub>1,fixed</sub> = 2πh r<sub>1</sub><super>2</super>ρ<sub>1</sub> - (πh/6)r<sub>2</sub><super>2</super>ρ<sub>2</sub>.')
p('This is exact for constant central density to a measured relative error of 2.22×10<super>-16</super>. It also restores the boundary weights required for the downstream formula to sum to 4πh Σr<sub>j</sub><super>2</super>ρ<sub>j</sub>. A fresh scripted build reproduces both saved probe CSV files byte for byte. The correction does not make the entire deposition scheme particle-mass conservative or positivity preserving for arbitrary sampled densities.')
p('Why a local defect need not spoil every bulk result','sub')
p('For fixed smooth density the mass offset is O(h<super>2</super>), so its force contribution at fixed r&gt;0 is O(h<super>2</super>/r<super>2</super>). The first-node inconsistency is nonuniform. Volume-weighted finite-p norms can still converge: for p&gt;3/2 the isolated force offset has norm O(h<super>3/p</super>), while its sup norm can remain O(1). Low angular-momentum particles can be more exposed than bulk moments.')
p('The published experiments employ weighted phase-space grids and roughly 10<super>7</super>-10<super>8</super> particles [8,10]. Our much smaller equal-weight Sobol ensembles do not reproduce those precision claims. No inference that the published scientific conclusions are invalid follows from this audit. No issue, author message or submission was sent.','small')

page();head('4. Paired dynamical and symmetry controls')
fig('kinetic_solver_audit.png',490,189)
p('<b>Figure 1.</b> A: actual-source constant-density probe. B: absolute moment-scale deviation from the known solution, 32,768 particles. C: normalized histories after a Newtonian similarity transformation; the lower curve is limited by floating-point arithmetic.','small')
rows=[['Case','N','Original error','Corrected error','Independent error']]
for name,label in [('classical','Zero tide'),('lambda_base_coarse','Λ, coarse'),('lambda_base_fine','Λ, fine'),('lambda_kick_fine','Λ, kick 0.05')]:
    x=fixed[name];rows.append([label,x['particles'],sci(original[name]['external_max_scale_error']),sci(x['external_max_scale_error']),sci(x['independent']['max_scale_error'])])
table(rows,[105,55,110,110,110])
p('The errors above are maximum deviations of the moment scale from the unperturbed analytic scale. In the perturbed row that deviation includes the physical response and is <b>not</b> an error estimate. The corrected and independent fine perturbed runs reach recorded maximum radii 0.49497 and 0.49496; the original code reaches 0.52515 despite its deceptively small moment deviation.')
p('In the unperturbed constant-Λ runs, correction removes all deletions at the external boundary. The original code deletes 7/8,192 and 13/32,768 particles. The continuum reference stays below radius 0.48. Corrected-versus-independent maximum moment discrepancy falls from 1.78×10<super>-4</super> to 4.39×10<super>-5</super> under combined refinement. Individual outliers should not be interpreted as physical escape.')
p('Independent similarity test','sub')
p('Set α=0 and λ=0.4. Apply r→λr, v→λ<super>-1/2</super>v, t→λ<super>3/2</super>t, h→λh, dt→λ<super>3/2</super>dt and C→λC, keeping M fixed. The same 8,192 initial particles and 104 observation times are paired. The maximum normalized scale discrepancy is 0.0228080 before correction and 6.88×10<super>-15</super> after correction. This is an independent symmetry check, not a fit to the exact trajectory.')
p('There are five original and five corrected external trajectories, compared with five independently evolved cases. Independent outputs are explicitly reused in corrected summaries; reuse is not counted as a second independent computation. All original outputs remain archived.','small')

page();head('5. Self-consistent nonhomologous experiment')
p('The independent solver deposits nonnegative mass into radial constant-density cells and recomputes enclosed mass at each kick in a kick-drift-kick integrator. A scrambled Sobol sample represents the exact reduced Kurth measure. The canonical velocity kick is')
eq('Δv<sub>r</sub> = ε(√C/R<sub>0</sub>) X(X<super>2</super>-5/7), &nbsp; ε=0.05.')
p('It preserves continuum density, angular momentum and Casimirs, and has zero first-order bulk radial moment because E[X<super>4</super>]-(5/7)E[X<super>2</super>]=0. The diagnostic reference does not enter the evolved force. T=4 spans approximately two reference breathing periods.')
fig('kinetic_confinement_diagnostics.png',470,348)
p('<b>Figure 2.</b> A: sampled candidates from identical source histories. B: accumulated variation changes with particle resolution even when bulk trajectories agree. C: nonuniform-density response exceeds the unperturbed sampling error. D: a prescribed static Plummer source is an unfavorable control for the uniform-reference criterion. Candidate counts are not continuum certificates.','small')
p('For each field sample the residual supremum is exact in radius for the deposited mesh, since m/r<super>3</super> is monotone within each cell after subtracting its constant term. Time integration uses trapezoids. Seventy-seven normalized inner radii are tested for the coherent bound; eighty physical inner barriers are tested for the variation condition. No between-step source enclosure is supplied.','small')

page();head('6. Resolution, falsification and scope')
rows=[['Run','N','h / dt','Max CDF<br/>distance','Coherent<br/>fraction, T=4','Variation<br/>fraction']]
for name,label in [('base','Base'),('base_time','Half dt'),('base_space','Half h'),('base_sample','Twice N'),('kick','Kick'),('kick_fine','Kick, refined'),('kick_seed','Second seed')]:
    x=data[name];b=x['budget'];rows.append([label,x['particles'],f"{x['dr']:g} / {x['dt']:g}",f"{x['max_cdf_error']:.5f}",f"{b['coherent_candidate_mass']:.4f}",f"{b['variation_candidate_mass']:.4f}"])
table(rows,[75,55,100,85,95,80])
p('The unperturbed time-step refinement changes the candidate fraction by about 0.00015, whereas doubling particle number changes it by about 0.043. Spatial refinement also changes it. Candidate fractions therefore retain visible discretization dependence and must not be quoted as precise continuum survival fractions. Every selected coherent candidate remained below unit normalized amplitude at all observed steps; every selected variation candidate remained within b=0.6. This is a useful falsification check, not a proof between observations.')
lo=min(data[n]['budget']['coherent_candidate_mass'] for n in ['kick','kick_fine','kick_seed'])
hi=max(data[n]['budget']['coherent_candidate_mass'] for n in ['kick','kick_fine','kick_seed'])
p(f'The three main perturbed cases retain coherent candidate fractions from {100*lo:.1f}% to {100*hi:.1f}% at T=4, while the sampled variation comparison has zero candidates. Their CDF departures from the uniform reference are roughly an order of magnitude larger than unperturbed sampling errors. The exact-source control also gives zero variation candidates at T=4, so this qualitative loss is not caused solely by particle noise.')
p('Adverse control and scientific limits','sub')
p(f'For a prescribed static Plummer source with scale 0.2, the static outer energy barrier selects {100*stat["rows"][0]["static_energy_candidate_mass"]:.2f}% of the same 32,768 initial states for all-future confinement within 0.6. The chosen uniform-reference residual has no candidates by T=0.25. Its positive residual accumulates despite stationarity. A suitable static energy condition is better matched to this source. This is not a self-consistent Plummer evolution experiment.')
p('No generic nonlinear stability result, all-future nonhomologous confinement result, galaxy survival probability, cosmological parameter constraint or full-GR extension has been established. Finite-particle force noise affects the variation budget particularly strongly. The exact source has W=2.53985 at T=4, while the baseline deposited source gives 4.57711; halving h increases that sampled cost to 5.17734. There is no legitimate noise subtraction that would automatically turn these values into rigorous bounds.')
p('Publication assessment','sub')
p('The pinned-source defect is suitable material for a reproducibility or software-correction note, subject to normal external review. The conditional theorem is an application of established mathematics. Its matched experiments support a methods direction, but neither priority nor practical astrophysical advantage has been established. This report is reviewable research evidence, not a claim of a submission-ready original-physics paper.')

page();head('7. Reproduction and primary sources')
p('The repository is the authoritative artifact. It includes source, raw observations, saved final particle states, original and corrected patches, source hashes, execution receipts, a research log and the complete mathematical derivation. The original external source remains in ignored tmp/ and is retrieved by pinned revision; it is not republished here.','small')
for command in ['python scripts/prepare_radvp.py','python scripts/prepare_radvp.py --origin-fix','python scripts/run_radvp_mass_probe.py','python scripts/audit_radvp_origin.py','python scripts/run_radvp_comparison.py','python scripts/run_radvp_comparison.py --origin-fix','python scripts/run_kinetic_diagnostics.py','python scripts/analyze_kinetic_controls.py','python scripts/plot_kinetic_validation.py','python -m pytest -q']:
    p(escape(command),'small')
p('The report builder additionally requires ReportLab, Noto and DejaVu fonts; these are separate from the physics runtime. Recorded physics environment: Python 3.14.8, NumPy 2.5.4, SciPy 1.18.1, Matplotlib 3.11.2, SymPy 1.14.0 and GCC 16.2.1. The full suite passes 93 tests. Optional python-flint 0.9.0 was used for earlier scalar arithmetic validation; the present kinetic source is not interval validated.','small')
refs=[
 '[1] Carrera &amp; Giulini (2010), Influence of global cosmological expansion on local dynamics and kinematics. Rev. Mod. Phys. 82, 169. doi:10.1103/RevModPhys.82.169.',
 '[2] Kunze (2021 preprint), A second look at the Kurth solution in galactic dynamics. arXiv:2107.01541. Introduction, theorem and scaling formulas checked.',
 '[3] Mitchell, Hwang &amp; Ryne (2021), Kurth Vlasov-Poisson Solution for a Beam in the Presence of Time-Dependent Isotropic Focusing. IPAC2021, WEPAB248.',
 '[4] Fimin (2026), Trapped Vlasov-Poisson-Λ Equilibria and Tidal Response. doi:10.4236/jamp.2026.1410201. Positive-Λ scaling equations in §3.5 checked independently.',
 '[5] Lund, Kikuchi &amp; Davidson (2009), Generation of initial kinetic distributions for simulation of long-pulse charged particle beams with high space-charge intensity. Phys. Rev. ST Accel. Beams 12, 114801. Appendix B read.',
 '[6] Söderlind (2006), The logarithmic norm. History and modern theory. BIT 46, 631-652. doi:10.1007/s10543-006-0069-9. University metadata/abstract read; inequality rederived here.',
 '[7] Kunze &amp; Ortega (2025), Bifurcation from the Kurth solution in galactic dynamics. arXiv:2512.07746v1. Theorems 1.5-1.6 and Proposition 10.2 inspected.',
 '[8] Straub (2024), Numerical experiments on stationary, oscillating, and damped spherical galaxy models. Physica D 470, 134351. doi:10.1016/j.physd.2024.134351. Numerical scheme in Appendix A.3 read.',
 '[9] Straub, radVP. https://github.com/c-straub/radVP. Pinned revision identified on page 4; accessed 7 November 2026.',
 '[10] Ramming &amp; Rein (2018), Oscillating solutions of the Vlasov-Poisson system: A numerical investigation. Physica D 365, 72-79. doi:10.1016/j.physd.2017.10.013. Algorithm and Kurth benchmark read.',
]
for text in refs:p(text,'small')

def decorate(canvas,doc):
    canvas.setTitle('Confinement diagnostics for breathing gravitating spheres')
    canvas.setAuthor('Cosmological local dynamics research project')
    canvas.setFont('Sans',7.5);canvas.setFillColor(gray)
    canvas.drawString(52,30,'Research record | 7 November 2026 | Unsubmitted technical report')
    canvas.drawRightString(A4[0]-52,30,str(doc.page))
    canvas.setStrokeColor(colors.HexColor('#c8d6df'));canvas.line(52,43,A4[0]-52,43)
doc=SimpleDocTemplate(str(OUT/'confinement_kinetic_report.pdf'),pagesize=A4,
                      rightMargin=52,leftMargin=52,topMargin=48,bottomMargin=56)
doc.build(story,onFirstPage=decorate,onLaterPages=decorate)
print(OUT/'confinement_kinetic_report.pdf')
