"""Search for delayed destructive interference using only endpoint tangent responses."""
import argparse
import itertools
import json
import numpy as np

from check_equilibrium_windows import DEFICIT, EPS, R, dm, impulse_at_radius
from reverse_escape_profile import CENTERS, radial_basis
from reverse_escape_tangent import CACHE

SIGMAS = (.01, .03)
DIM = len(CENTERS)


def powers():
    r = np.linspace(0, R, 8193)
    columns = np.array([r*radial_basis((r/R)**2,i) for i in range(DIM)])
    gram = np.trapezoid(columns[:,None,:]*columns[None,:,:]*dm(r), r, axis=-1)
    original = r*impulse_at_radius(r, "A")/EPS
    return gram, np.trapezoid(original**2*dm(r), r)


def responses(level):
    def work(i, s):
        data = json.loads((CACHE / f"g{i}_{level}_{s:g}.json").read_text())
        return [e["work"] for e in data["epochs"]]
    return np.array([[work(i,s) for s in SIGMAS] for i in range(DIM)])


def shapes(rng):
    # Try simple pulses first. The nine-dimensional samples provide a check
    # on whether a delay requires fine control of the initial velocity field.
    for nterms, number in ((2, 360), (3, 500), (4, 180)):
        for ids in itertools.combinations(range(DIM), nterms):
            c = np.zeros((number, DIM))
            if nterms == 2:
                phase = 2*np.pi*np.arange(number)/number
                c[:,ids] = np.c_[np.cos(phase), np.sin(phase)]
            else:
                c[:,ids] = rng.normal(size=(number, nterms))
            yield c
    for _ in range(30):
        yield rng.normal(size=(512, DIM))


def cancellation_shapes(columns, rng):
    """Target a low net harmonic at two distinct clocks on five basis rings."""
    phases = 2*np.pi*np.arange(columns.shape[-1])/columns.shape[-1]
    z = 2*np.mean(columns*np.exp(-1j*phases), axis=-1)
    combinations = np.array(list(itertools.combinations(range(DIM), 5)))
    for low in range(6, 20):
        for high in range(low+3, min(low+12, 25)):
            # Four real constraints in five unknowns leave a kick direction.
            matrix = np.array([z[:,0,low-1].real,z[:,0,low-1].imag,
                               z[:,1,high-1].real,z[:,1,high-1].imag])
            selected = matrix.T[combinations].transpose(0,2,1)
            _, _, vh = np.linalg.svd(selected, full_matrices=True)
            c = np.zeros((len(combinations), DIM))
            c[np.arange(len(c))[:,None], combinations] = vh[:,-1,:]
            yield np.concatenate((c,-c))
        # With all nine rings project generic smooth kicks onto the same
        # cancellation constraints to check the effect of the sparsity choice.
        for high in (low+4, low+7):
            matrix = np.array([z[:,0,low-1].real,z[:,0,low-1].imag,
                               z[:,1,high-1].real,z[:,1,high-1].imag])
            null = np.linalg.svd(matrix, full_matrices=True)[2][4:]
            yield rng.normal(size=(120,len(null)))@null


def gaps(peak, threshold):
    quiet = peak < threshold
    start = quiet.argmax(axis=-1)
    stop = 28-quiet[...,::-1].argmax(axis=-1)
    length = quiet.sum(axis=-1)
    admissible = (start >= 1) & (stop <= 27) & (length >= 2) & (stop-start == length)
    return start, stop, admissible


def score(peaks):
    start, stop, admissible = gaps(peaks, DEFICIT)
    shift = np.minimum(start[:,1]-start[:,0], stop[:,1]-stop[:,0])
    # Worst-direction perturbation of each peak by 0.025, to avoid optimizing
    # a single grazing clock. Require at least one common quiet window.
    early, _, ok1 = gaps(peaks[:,1], DEFICIT+.025)
    late, _, ok2 = gaps(peaks[:,0], DEFICIT-.025)
    # For closure a raised threshold moves the hot start earlier, while for
    # reopening it moves the hot stop later. Use opposite errors for the latter.
    _, early_end, ok3 = gaps(peaks[:,1], DEFICIT-.025)
    _, late_end, ok4 = gaps(peaks[:,0], DEFICIT+.025)
    robust = np.minimum(early-late, early_end-late_end)
    robust = np.where(ok1 & ok2 & ok3 & ok4, robust, -1)
    troughs = np.argmin(peaks,axis=2)
    held = (admissible.all(axis=1) & (shift>=2) & (start[:,1]<stop[:,0])
            & (troughs[:,1]>=troughs[:,0]+2))
    boundary_margin = np.min(abs(peaks-DEFICIT),axis=(1,2))
    return np.where(held, robust + .22*shift + 3*np.minimum(boundary_margin,.05), -100.)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--level", default="screen")
    parser.add_argument("--check-level")
    parser.add_argument("--name", default="proposal")
    args = parser.parse_args()
    rng = np.random.default_rng(20261119)
    gram, energy = powers()
    columns = responses(args.level)
    grids = [columns] if args.check_level is None else [columns, responses(args.check_level)]
    subsets = [g[...,::16].reshape(DIM,-1).copy() for g in grids]
    pool = []
    totals = accepted = 0
    for c in itertools.chain(shapes(rng), cancellation_shapes(columns,rng)):
        c *= np.sqrt(energy/np.einsum("ni,ij,nj->n",c,gram,c))[:,None]
        ranks = np.minimum.reduce([score((c@subset).reshape(len(c),2,28,-1).max(axis=-1))
                                   for subset in subsets])
        totals += len(c)
        accepted += int(sum(ranks > -100))
        for i in np.argsort(ranks)[-4:]:
            if ranks[i] > -100:
                pool.append(c[i].copy())
    if not pool:
        raise RuntimeError("No reversal in the smooth basis search")
    c = np.array(pool)
    final_scores = []
    for batch in np.array_split(c, 1+len(c)//64):
        ranks = np.minimum.reduce([score((batch@g.reshape(DIM,-1)).reshape(len(batch),2,28,-1).max(axis=-1))
                                   for g in grids])
        final_scores.extend(ranks)
    # Favor simpler radial shapes when timing is similarly robust.
    ranks = np.array(final_scores) - .4*(np.count_nonzero(c,axis=1)-2)
    best = int(np.argmax(ranks))
    peak = (c[best]@columns.reshape(DIM,-1)).reshape(2,28,-1).max(axis=2)
    signed = (c[best]@columns.reshape(DIM,-1)).reshape(2,28,-1)
    phase = 2*np.pi*np.arange(signed.shape[-1])/signed.shape[-1]
    harmonic = abs(2*np.mean(signed*np.exp(-1j*phase), axis=-1))
    record = dict(coefficients=c[best].tolist(), basis_centers=CENTERS.tolist(),
                  harmonic_minimum_windows=(1+harmonic.argmin(axis=1)).tolist(),
                  harmonic_minimum_amplitudes=harmonic.min(axis=1).tolist(),
                  basis_width=.065, physical_rms_over_epsilon=float(np.sqrt(energy)),
                  designs_evaluated=totals, screen_accepted=accepted, full_phase_rescored=len(c),
                  design_level=args.level, independent_screen=args.check_level, design_sigmas=list(SIGMAS), score=float(ranks[best]),
                  screen_peaks=peak.tolist())
    (CACHE / (args.name+".json")).write_text(json.dumps(record, indent=2)+"\n")
    for s, p in zip(SIGMAS, peak):
        print(s, "quiet", (np.flatnonzero(p<DEFICIT)+1).tolist(), "min", p.argmin()+1)
    print(record["coefficients"], "accepted",accepted,"/",totals)


if __name__=="__main__":
    main()
