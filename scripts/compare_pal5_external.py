"""Score the four frozen CFHT shapes on the Patrick et al. DECaLS release."""
import argparse
import hashlib
import io
import json
import tarfile
import urllib.request

import numpy as np
from scipy.interpolate import CubicSpline, PchipInterpolator
from scipy.stats import spearmanr

from pal5_catalogs import ANGLE, CENTER, DEST as CFHT, ROOT, coords, direction
from test_pal5_clock import FitBank, map_history, templates

DEST = ROOT / "results/escape_observation_followup"
RAW = ROOT / "data/escape_observation_followup/raw"


def verify_sources(fetch=False):
    RAW.mkdir(parents=True, exist_ok=True)
    archives = {}
    for name, meta in json.loads((DEST / "sources.json").read_text()).items():
        path = RAW / name
        if fetch and not path.is_file():
            if "archive" in meta:
                url = meta["archive"]
                if url not in archives:
                    with urllib.request.urlopen(url, timeout=90) as response:
                        archives[url] = response.read()
                    if hashlib.sha256(archives[url]).hexdigest() != meta["archive_sha256"]:
                        raise ValueError(f"Source archive changed at {url}")
                with tarfile.open(fileobj=io.BytesIO(archives[url])) as archive:
                    contents = archive.extractfile(meta["member"]).read()
            else:
                with urllib.request.urlopen(meta["url"], timeout=90) as response:
                    contents = response.read()
            if hashlib.sha256(contents).hexdigest() != meta["sha256"]:
                raise ValueError(f"Source changed at {meta['url']}")
            path.write_bytes(contents)
        if hashlib.sha256(path.read_bytes()).hexdigest() != meta["sha256"]:
            raise ValueError(f"Checksum mismatch for {name}")


def frozen_shapes(s, calibration, measurements):
    old = json.loads((CFHT / "clock_test.json").read_text())["profiles"]["primary"]
    shapes = {}
    fraction = (s - 1) / 11.5
    for name, fit in old["fits"].items():
        prediction = np.interp(fraction, [0, 1], fit["endpoints"])
        if name != "smooth":
            bank, mappings = map_history(templates()[name], s, .5)
            selected, = np.flatnonzero(np.isclose(mappings, fit["mapping"]).all(axis=1))
            prediction *= bank[selected]
        np.testing.assert_allclose(prediction[calibration], fit["predicted"], atol=1e-10)
        shapes[name] = prediction
    # Reproduce the published scan order and the original CFHT chi-square.
    bumps = [np.ones_like(s)]
    for center in np.arange(1, 12.6, .5):
        for width in (.5, 1., 2., 3.5):
            for height in (.25, .5, 1., 2., 4.):
                bumps.append(1 + height * np.exp(-.5 * ((s - center) / width)**2))
    bumps = np.asarray(bumps)
    error = np.asarray(measurements["error"])[calibration]
    y = np.asarray(measurements["excess"])[calibration]
    bank = FitBank(bumps[:, calibration], s[calibration], error)
    _, index, a, b = bank.best(y[None, :])
    shapes["spatial_bump"] = bumps[index[0]] * ((1-fraction)*a[0] + fraction*b[0])
    residuals = (shapes["spatial_bump"][calibration] - y) / error
    np.testing.assert_allclose(residuals @ residuals, old["free_spatial_bump_chi2"], atol=1e-10)
    return shapes


def external_coords(s, b, rotation):
    ra, dec = np.radians(CENTER)
    angle = np.radians(ANGLE)
    center = direction(*CENTER)
    east = np.array([-np.sin(ra), np.cos(ra), 0])
    north = np.array([-np.cos(ra)*np.sin(dec), -np.sin(ra)*np.sin(dec), np.cos(dec)])
    along = np.cos(angle)*east + np.sin(angle)*north
    across = -np.sin(angle)*east + np.cos(angle)*north
    b = np.radians(b)
    lon = np.radians(s)
    vector = (np.outer(np.cos(b)*np.cos(lon), center) + np.outer(np.cos(b)*np.sin(lon), along)
              + np.outer(np.sin(b), across))
    external = vector @ rotation.T
    return (np.degrees(np.arctan2(external[:, 1], external[:, 0])),
            np.degrees(np.arcsin(external[:, 2])))


def aperture_density(edges, center, rotation, intensity, width, external_track, order=24):
    """Apply the three original CFHT strips to the external 2D stream model."""
    z, weights = np.polynomial.legendre.leggauss(order)
    along = (edges[:-1]+edges[1:])[:, None]/2 + np.diff(edges)[:, None]*z/2
    result = np.zeros(len(edges)-1)
    for left, right, weight in ((-.22,.22,1.), (-.92,-.48,-.5), (.48,.92,-.5)):
        b = center(along)[:, :, None] + (left+right)/2 + z*(right-left)/2
        s = np.broadcast_to(along[:, :, None], b.shape)
        phi, across = external_coords(s.ravel(), b.ravel(), rotation)
        sigma = width(phi)
        assert np.all(sigma > 0)
        pdf = np.exp(-.5*((across-external_track(phi))/sigma)**2) / (np.sqrt(2*np.pi)*sigma)
        jacobian = np.cos(np.radians(b.ravel())) / np.cos(np.radians(across))
        density = (intensity(phi)*pdf*jacobian).reshape(b.shape)
        result += weight * (right-left)/4 * np.einsum("ijk,j,k->i", density, weights, weights)
    return result


def score(target, shapes, cal, test, normalization):
    scores = {}
    for name, shape in shapes.items():
        if normalization == "least_squares":
            scale = (shape[cal] @ target[cal]) / (shape[cal] @ shape[cal])
        elif normalization == "equal_total":
            scale = target[cal].sum() / shape[cal].sum()
        else:
            raise ValueError(normalization)
        prediction = scale * shape
        residual = prediction[test] - target[test]
        scores[name] = dict(scale=float(scale), sse=float(residual @ residual),
                            fractional_rms=float(np.sqrt((residual**2).mean()) / target[test].mean()),
                            spearman=float(spearmanr(prediction[test], target[test]).statistic),
                            predicted=prediction.tolist())
    return scores


def compare():
    from astropy.table import Table
    measurements = json.loads((CFHT / "measurements.json").read_text())
    primary = measurements["profiles"]["primary"]
    s = np.asarray(primary["position"])
    edges = np.asarray(primary["edges"])
    cal = np.asarray(primary["keep"])
    shapes = frozen_shapes(s, cal, primary)
    intensities = Table.read(RAW / "spline_nodes_intensity.fits")
    nodes = intensities[intensities["stream"] == "pal_5_trailing"]
    x = np.asarray(nodes["phi1"])
    spl = CubicSpline(x, nodes["mean"], bc_type="natural", extrapolate=False)
    matrices = Table.read(RAW / "rotation_matrices.fits")
    row, = matrices[matrices["Stream"] == "Palomar 5"]
    rotation = np.array([[row[f"R{i}{j}"] for j in (1, 2, 3)] for i in (1, 2, 3)])
    track = Table.read(RAW / "stream_track_pal_5_trailing.fits")
    xyz = direction(track["RA"], track["Dec"]) @ rotation.T
    check = np.degrees(np.arctan2(xyz[:, 1], xyz[:, 0]))
    np.testing.assert_allclose(check, track["phi1"], atol=1e-5)
    center = np.polynomial.Polynomial([0, *measurements["kinematics"]["track_coefficients"]])
    edge_phi, _ = external_coords(edges, center(edges), rotation)
    track_s = coords(track["RA"], track["Dec"])[0]
    independent_edges = PchipInterpolator(track_s, track["phi1"], extrapolate=False)(edges)
    assert np.all(np.diff(edge_phi) > 0)
    lo, hi = max(x.min(), min(track["phi1"])), min(x.max(), max(track["phi1"]))
    support = (edge_phi[:-1] >= lo) & (edge_phi[1:] <= hi)
    assert np.all(support[cal]) and np.all(support), "recheck unsupported bins for this release"
    held = support & ~cal
    def bin_density(spline, e):
        return np.diff(spline.antiderivative()(e)) / np.diff(edges)
    y = bin_density(spl, edge_phi)
    def published_spline(filename):
        table = Table.read(RAW / filename)
        selected = table[table["stream"] == "pal_5_trailing"]
        return CubicSpline(selected["phi1"], selected["mean"], bc_type="natural", extrapolate=False)
    geometry = [published_spline(f"spline_nodes_{quantity}.fits") for quantity in ("sigma", "phi_2")]
    aperture = aperture_density(edges, center, rotation, spl, *geometry)
    np.testing.assert_allclose(aperture, aperture_density(edges, center, rotation, spl, *geometry, order=48),
                               atol=1e-9, rtol=1e-8)
    alternatives = {"same_total": (y, "equal_total"),
                    "external_track": (bin_density(spl, independent_edges), "least_squares"),
                    "shape_preserving_nodes": (bin_density(PchipInterpolator(x, nodes["mean"]), edge_phi), "least_squares"),
                    "matched_aperture": (aperture, "least_squares")}
    out = dict(s=s.tolist(), calibration=cal.tolist(), heldout=held.tolist(), phi1_edges=edge_phi.tolist(),
               profile=y.tolist(), primary=score(y, shapes, cal, held, "least_squares"),
               nodes={k:np.asarray(nodes[k]).tolist() for k in ("phi1", "mean", "16th", "84th")},
               variants={key:score(target, shapes, cal, held, norm) for key,(target,norm) in alternatives.items()},
               matched_aperture_profile=aperture.tolist(),
               max_track_offset_deg=float(max(abs(independent_edges-edge_phi))))
    losses = {k:(np.asarray(f["predicted"])-y)**2 for k,f in out["primary"].items()}
    delta = losses["original"] - losses["reversal"]
    out["sensitivity_to_location"] = dict(late_closer=int(np.sum(delta[held] > 0)),
        block_early_minus_late_sse=[float(delta[group].sum()) for group in np.array_split(np.where(held)[0], 3)],
        mean_absolute_error={k:float(np.sqrt(v[held]).mean()) for k,v in losses.items()})
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--download", action="store_true")
    verify_sources(parser.parse_args().download)
    results = compare()
    (DEST / "pal5_external.json").write_text(json.dumps(results, indent=2, allow_nan=False)+"\n")
    print({k:round(v["fractional_rms"],4) for k,v in results["primary"].items()})
