"""Reconstruct the endpoint forecast from response columns and bound kick-shape errors."""
import argparse
import json
import numpy as np

from check_equilibrium_windows import DEFICIT
from design_escape_reversal import powers, responses
from reverse_escape_profile import DEST, coefficients_for


def evaluate(grids, coefficients):
    gram, norm_sq = powers()
    inverse = np.linalg.inv(gram)
    summary = {}
    for name, columns in grids.items():
        work = np.einsum("i,istp->stp", coefficients, columns)
        # A perturbation with physical rms <= f * rms(original) changes the work
        # by <= f * sensitivity, from Cauchy-Schwarz in the kick energy norm.
        sensitivity = np.sqrt(norm_sq * np.einsum("istp,ij,jstp->stp", columns, inverse, columns,
                                                    optimize=True))
        distances = (work-DEFICIT)/np.maximum(sensitivity,1e-15)
        open_margin = distances.max(axis=-1)
        closed_margin = -distances.max(axis=-1)
        # Closed means every signed phase stays below threshold; open needs one.
        early = np.minimum(closed_margin[0],open_margin[1])
        late = np.minimum(open_margin[0],closed_margin[1])
        summary[name] = dict(early=early.tolist(), late=late.tolist(),
                             endpoint_peaks=work.max(axis=-1).tolist())
    early = np.min([row["early"] for row in summary.values()],axis=0)
    late = np.min([row["late"] for row in summary.values()],axis=0)
    pairs = np.minimum(early[:,None],late[None,:])
    pairs[np.tril_indices(28)] = -np.inf
    i,j = np.unravel_index(np.argmax(pairs),pairs.shape)
    return dict(grids=summary, robust_early_window=int(i+1), robust_late_window=int(j+1),
                common_fractional_rms_radius=float(pairs[i,j]))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--package", action="store_true", help="rebuild the response archive from new column runs")
    package = parser.parse_args().package
    source = DEST/"basis_response.npz"
    if package or not source.exists():
        np.savez_compressed(source, **{level:responses(level) for level in ("fine","high")})
    with np.load(source) as archive:
        result = evaluate(dict(archive), coefficients_for("reversal"))
    (DEST/"design_checks.json").write_text(json.dumps(result,indent=2)+"\n")
    print(result["robust_early_window"],result["robust_late_window"],result["common_fractional_rms_radius"])


if __name__=="__main__":
    main()
