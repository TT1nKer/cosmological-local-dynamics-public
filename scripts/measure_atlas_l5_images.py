"""Measure the aperture dependence of centroids on independently selected ZTF pixels."""

from collections import defaultdict
import json

from astropy.io import fits
from astropy.wcs import WCS
import numpy as np
from scipy.ndimage import gaussian_filter, maximum_filter
from scipy.stats import binomtest

from atlas_l5_images import ZCACHE
from atlas_l5_orbit import DATA


def robust_noise(a):
    return max(1e-6, 1.4826 * np.nanmedian(abs(a - np.nanmedian(a))))


def aperture(patch, dx, dy, radius):
    # Fractional circular apertures suppress shifts caused solely by pixel phase.
    area = np.zeros_like(dx)
    mx, my = np.zeros_like(dx), np.zeros_like(dy)
    for sx in (np.arange(7) + 0.5) / 7 - 0.5:
        for sy in (np.arange(7) + 0.5) / 7 - 0.5:
            mask = (dx + sx) ** 2 + (dy + sy) ** 2 <= radius ** 2
            area += mask
            mx += mask * (dx + sx)
            my += mask * (dy + sy)
    area /= 49
    flux = np.sum(patch * area)
    if flux <= 0:
        return None
    offset = np.array([np.sum(mx * patch), np.sum(my * patch)]) / (49 * flux)
    return offset, flux, area.sum()


def measure_source(img, start, peaks, background, sigma, seeing, gain, radii=(2.5, 6)):
    x, y = start
    iy, ix = np.rint([y, x]).astype(int)
    factor = radii[1] / 6
    half = int(np.ceil(16 * factor)) + 1
    if min(ix, iy, img.shape[1] - 1 - ix, img.shape[0] - 1 - iy) <= half:
        return None, "edge"
    stamp = img[iy-half:iy+half+1, ix-half:ix+half+1]
    yy, xx = np.indices(stamp.shape)
    xx, yy = xx + ix - half, yy + iy - half
    if not np.isfinite(stamp).all():
        return None, "nonfinite"
    radius = np.hypot(xx - x, yy - y)
    ring = stamp[(radius >= 10*factor) & (radius <= 16*factor)]
    sky = np.median(ring)
    scatter = robust_noise(ring)
    clean = ring[abs(ring - sky) < 3 * scatter]
    if not len(clean):
        return None, "empty_sky"
    flux = stamp - np.median(clean)
    width = max(1.1, seeing / 2.355)
    for _ in range(10):
        r2 = (xx - x) ** 2 + (yy - y) ** 2
        weight = np.exp(-0.5 * r2 / width ** 2) * (r2 <= (4*factor)**2) * flux
        if weight.sum() <= 0:
            return None, "no_positive_core"
        x, y = (xx * weight).sum() / weight.sum(), (yy * weight).sum() / weight.sum()
    if np.hypot(x - start[0], y - start[1]) > 3*factor:
        return None, "unstable_core"
    # Require an isolated local brightness peak. A distinct peak well within the
    # outer aperture can create a false photocentre displacement.
    max_flux = np.max(flux[r2 <= radii[0]**2])
    for xp, yp in peaks:
        sep = np.hypot(xp - x, yp - y)
        if 2.4*factor < sep <= 7*factor and img[yp, xp] - background > max(4 * sigma, 0.08 * max_flux):
            return None, "nearby_peak"
    a = aperture(flux, xx - x, yy - y, radii[0])
    b = aperture(flux, xx - x, yy - y, radii[1])
    if a is None or b is None:
        return None, "empty_aperture"
    snr = a[1] / np.sqrt(a[2] * scatter ** 2 + a[1] / gain)
    if snr < 10:
        return None, "low_snr"
    return {"centre": np.array([x, y]), "dxy": b[0] - a[0],
            "small_xy": np.array([x, y]) + a[0], "snr": float(snr), "flux": float(a[1])}, None


def measure_image(row):
    path = ZCACHE / row["id"]
    img, head = fits.getdata(path, header=True)
    return measure_array(img.astype(float), WCS(head).celestial, head, row)


def measure_array(img, wcs, head, row, scale=1.01, radii=(2.5, 6)):
    xy = wcs.all_world2pix([[row["ra"], row["dec"]]], 0)[0]
    background = np.nanmedian(img)
    sigma = robust_noise(img)
    smooth = gaussian_filter(np.nan_to_num(img - background), 0.85)
    ispeak = (smooth == maximum_filter(smooth, size=5)) & (smooth > 3.5 * robust_noise(smooth))
    py, px = np.nonzero(ispeak)
    peaks = np.column_stack([px, py])
    near = np.hypot(px - xy[0], py - xy[1]) <= 4 / scale
    if not np.any(near):
        return {"status": "no_core_at_ephemeris"}
    target_peak = peaks[near][np.argmax(smooth[py[near], px[near]])]
    common = (peaks, background, sigma, row["seeing_arcsec"] / scale, head.get("GAIN", 1.0), radii)
    source, reason = measure_source(img, target_peak, *common)
    if reason:
        return {"status": reason}
    centre = source["centre"]
    local = wcs.all_pix2world([centre, centre + [1, 0], centre + [0, 1]], 0)
    matrix = (local[1:] - local[:1]).T * 3600
    matrix[0] = ((matrix[0] + 648000) % 1296000 - 648000) * np.cos(np.deg2rad(local[0, 1]))
    small_offset = matrix @ (source["small_xy"] - xy)
    if np.linalg.norm(small_offset) > 4:
        return {"status": "outside_4_arcsec"}
    stars = []
    for x, y in peaks:
        if np.linalg.norm(centre - [x, y]) < 17*radii[1]/6 or img[y, x] > min(48000, head.get("SATURATE", 48000)):
            continue
        star, reason = measure_source(img, (x, y), *common)
        if not reason:
            stars.append(star)
    stars.sort(key=lambda star: abs(np.log(star["flux"] / source["flux"])))
    stars = stars[:12]
    if len(stars) < 3:
        return {"status": "fewer_than_three_control_stars", "snr": source["snr"], "n_control": len(stars)}
    controls = np.array([matrix @ star["dxy"] for star in stars])
    raw = matrix @ source["dxy"]
    control = np.median(controls, axis=0)
    corrected = raw - control
    pa = np.deg2rad(row["antisolar_pa_deg"])
    along = np.array([np.sin(pa), np.cos(pa)])
    across = np.array([np.cos(pa), -np.sin(pa)])
    return {"status": "accepted", "snr": source["snr"], "n_control": len(stars),
            "source_pixel_xy_zero_based": centre.tolist(),
            "small_minus_ephemeris_east_north": small_offset.tolist(),
            "raw_east_north": raw.tolist(), "star_control_east_north": control.tolist(),
            "control_along_arcsec": float(control @ along),
            "control_star_arcsec": controls.tolist(),
            "along_arcsec": float(corrected @ along), "perpendicular_arcsec": float(corrected @ across)}


def summary(rows):
    if not rows:
        return {"n_nights": 0, "passes": False}
    arr = np.array(rows)
    n = len(arr)
    k = int(sum(arr[:, 0] > 0))
    med = np.median(arr, axis=0)
    p = binomtest(k, n, 0.5, alternative="greater").pvalue
    rng = np.random.default_rng(29112026)
    boot = np.median(rng.choice(arr[:, 0], size=(5000, n)), axis=1)
    return {"n_nights": n, "positive_nights": k, "median_along_arcsec": float(med[0]),
            "median_perpendicular_arcsec": float(med[1]), "one_sided_sign_p": float(p),
            "night_bootstrap_median_95pct_arcsec": np.quantile(boot, [0.025, 0.975]).tolist(),
            "passes": bool(n >= 8 and med[0] >= 0.10 and p < 0.05)}


def main():
    selected = json.loads((DATA / "ztf_selection.json").read_text())["selected"]
    rows, nightly = [], defaultdict(list)
    for item in selected:
        result = measure_image(item)
        print(item["id"], result["status"], round(result.get("along_arcsec", 0), 3), flush=True)
        rows.append({"id": item["id"], "night": item["night"], **result})
        if result["status"] == "accepted":
            nightly[item["night"]].append([result["along_arcsec"], result["perpendicular_arcsec"]])
    means = {k: np.mean(v, axis=0).tolist() for k, v in sorted(nightly.items())}
    output = {"images": rows, "nightly": means, "all": summary(list(means.values())),
              "by_season": {y: summary([v for k, v in means.items() if k.startswith(y)]) for y in ("2025", "2026")}}
    (DATA / "ztf_measurements.json").write_text(json.dumps(output, indent=2, allow_nan=False) + "\n")
    print(output["all"], flush=True)


if __name__ == "__main__":
    main()
