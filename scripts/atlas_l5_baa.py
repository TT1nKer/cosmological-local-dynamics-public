"""Measure extended morphology on attributed, compass-labelled BAA display images."""

import argparse
import csv
import hashlib
import json

from astropy.time import Time
import numpy as np
from PIL import Image
import requests
from scipy.ndimage import gaussian_filter, map_coordinates, maximum_filter
from scipy.signal import fftconvolve
from scipy.spatial import cKDTree

from atlas_l5_images import Sky
from atlas_l5_orbit import CACHE, DATA, Planets
from atlas_l5_tails import direction, distance
from fit_atlas_l5 import save


BASE = "https://britastro.org/cometobs/2024l5/"
FRAMES = [
    ("2024l5_20250323_2348_pcarson", "2025-03-23T23:48:00", (802, 622)),
    ("2024l5_20250327_1146_molason", "2025-03-27T11:46:00", None),
    ("2024l5_20250408_0133_pcarson", "2025-04-08T01:33:00", (804, 580)),
]


def download():
    folder = CACHE / "baa"
    folder.mkdir(parents=True, exist_ok=True)
    for key, _, _ in FRAMES:
        r = requests.get(BASE+key+".jpg", timeout=45)
        r.raise_for_status()
        (folder/(key+".jpg")).write_bytes(r.content)


def star_catalogue():
    sky = Sky(Planets(last="2027-01-01"), json.loads((DATA/"full_fit.json").read_text())["gravity"]["params"])
    lon, c, s = json.loads((DATA/"stations.json").read_text())["Z10"]
    site = [c*np.cos(np.deg2rad(lon)), c*np.sin(np.deg2rad(lon)), s]
    for key, epoch, approx in FRAMES:
        if approx is None:
            continue
        ra, dec, *_ = sky.at(Time(epoch, scale="utc").jd, site=site)
        query = ("SELECT source_id,ra,dec,pmra,pmdec,phot_g_mean_mag FROM gaia.dr3lite "
                 f"WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra[0]:.8f},{dec[0]:.8f},0.075)) "
                 "AND phot_g_mean_mag<20")
        r = requests.get("https://dc.g-vo.org/tap/sync", params={"REQUEST": "doQuery", "LANG": "ADQL",
                         "FORMAT": "csv", "QUERY": query}, timeout=45)
        r.raise_for_status()
        if not r.text.startswith("source_id,ra,dec,"):
            raise ValueError("Gaia positional reference unavailable")
        (DATA/(key+"_gaia.csv")).write_text(r.text.replace("\r\n", "\n"))


def catalogue_mask(key, img, axis, core, sky, epoch, observed_site):
    stars = list(csv.DictReader((DATA/(key+"_gaia.csv")).read_text().splitlines()))
    t = Time(epoch, scale="utc")
    ra, dec, *_ = sky.at(t.jd, site=observed_site)
    mag = np.array([float(r["phot_g_mean_mag"]) for r in stars])
    projected = []
    for r in stars:
        east = (float(r["ra"])-ra[0])*3600*np.cos(np.deg2rad(dec[0]))
        north = (float(r["dec"])-dec[0])*3600
        years = (t.jyear - 2016)/1000
        projected.append([east + years*float(r["pmra"] or 0), north + years*float(r["pmdec"] or 0)])
    xy = np.asarray(core) - np.array(projected)/1.22
    a = np.deg2rad(axis)
    unit = np.array([np.cos(a), np.sin(a)])
    perp = np.array([-unit[1], unit[0]])
    k_y, k_x = np.mgrid[-24:25, -24:25]
    u, v = k_x*unit[0] + k_y*unit[1], k_x*perp[0] + k_y*perp[1]
    template = np.exp(-0.5*(v/1.9)**2)*(abs(u)<=14)
    smooth = fftconvolve(img, template/template.sum(), mode="same")
    lo = np.median(smooth)
    noise = 1.4826*np.median(abs(smooth-lo))
    dist, _ = cKDTree(xy[mag<=18]).query(xy, k=2)
    initial, matches = [], []
    for j in np.flatnonzero((mag<=17.6) & (dist[:,1]>22) & (np.linalg.norm(xy-core, axis=1)>70)):
        x, y = np.rint(xy[j]).astype(int)
        patch = smooth[y-10:y+11, x-10:x+11]
        iy, ix = np.unravel_index(np.argmax(patch), patch.shape)
        if patch[iy, ix] > lo+7*noise and 0<ix<20 and 0<iy<20:
            initial.append([xy[j,0]-core[0], xy[j,1]-core[1], 1])
            matches.append([x+ix-10, y+iy-10])
    xx, yy = np.array(initial), np.array(matches)
    use = np.ones(len(yy), dtype=bool)
    if sum(use) < 6:
        raise ValueError("Insufficient independent Gaia registration stars")
    for _ in range(3):
        transform = np.linalg.lstsq(xx[use], yy[use], rcond=None)[0]
        delta = np.linalg.norm(xx@transform-yy, axis=1)
        use = delta < max(2.2, np.median(delta[use])+2.5*np.median(abs(delta[use]-np.median(delta[use]))))
    points = np.c_[xy-np.asarray(core), np.ones(len(xy))] @ transform
    masks = []
    for mult in (1.0, 1.4):
        mask = np.zeros(img.shape, dtype=np.uint8)
        for (x, y), m in zip(points, mag):
            # Broad halos of saturated stars survive a thin linear-streak mask.
            radius = max(3.2, 4.5*10**((17.0-m)/7.2))*mult
            step = int(np.ceil(20+radius))
            x0, y0 = int(x)-step, int(y)-step
            gy, gx = np.mgrid[y0:y0+2*step+1, x0:x0+2*step+1]
            u = (gx-x)*unit[0] + (gy-y)*unit[1]
            v = (gx-x)*perp[0] + (gy-y)*perp[1]
            inside = np.maximum(0, abs(u)-17)**2 + v**2 <= radius**2
            mask[y0:y0+2*step+1, x0:x0+2*step+1] |= inside
        masks.append(mask)
    near = np.linalg.norm(points-core, axis=1) < 75
    report = {"catalog_stars": len(stars), "registration_stars": int(sum(use)),
              "registration_rms_px": float(np.sqrt(np.mean(delta[use]**2))),
              "stars_within_75_px": [{"id": stars[i]["source_id"], "g": mag[i], "image_xy": points[i].tolist()}
                                     for i in np.flatnonzero(near)]}
    return masks, report


def stellar_trails(img):
    # Estimate the trail axis on the surrounding stellar field, away from text.
    field = gaussian_filter(img[240:-100, 100:-100], 1.4)
    gy, gx = np.gradient(field)
    weight = (field > np.percentile(field, 98)) & (field < 240)
    angle = 0.5*np.arctan2(2*np.sum(gx[weight]*gy[weight]), np.sum(gx[weight]**2-gy[weight]**2)) + np.pi/2
    dx, dy = np.cos(angle), np.sin(angle)
    yy, xx = np.indices(img.shape, dtype=float)
    smooth = gaussian_filter(img, 1.2)
    # A long bright ridge relative to both sides identifies a tracked field star.
    def line(offset):
        return np.min([map_coordinates(smooth, [yy+t*dy+offset*dx, xx+t*dx-offset*dy],
                                       order=1, mode="nearest") for t in np.arange(-8, 9, 4)], axis=0)
    ridge = line(0) - (line(-5)+line(5))/2
    cut = np.median(ridge) + 5 * 1.4826*np.median(abs(ridge-np.median(ridge)))
    mask = (maximum_filter(ridge > cut, size=9) | (smooth > 180)).astype(np.uint8)
    return mask, float(np.rad2deg(angle)%180)


def profiles(img, mask, core, inner, outer):
    x, y = core
    # North is up and east is left on both Carson frames, as marked in-camera.
    a = np.deg2rad(np.arange(0., 360., 4.))
    radii = np.arange(inner, outer+0.1, 1.)
    xx = x - np.sin(a[:, None])*radii
    yy = y - np.cos(a[:, None])*radii
    sample = map_coordinates(img, [yy, xx], order=1)
    unusable = map_coordinates(mask, [yy, xx], order=0) > 0
    sample[unusable] = np.nan
    valid = np.sum(np.isfinite(sample), axis=1) >= 0.5*len(radii)
    if sum(valid) < 0.55*len(a):
        return None
    flux = np.array([np.median(values[np.isfinite(values)]) for values in sample[valid]])
    # The first angular harmonic finds the side of excess light. Symmetric coma
    # and background cancel. Fit a constant as masks create angular gaps.
    cs = np.column_stack([np.ones(sum(valid)), np.sin(a[valid]), np.cos(a[valid])])
    coef = np.linalg.lstsq(cs, flux, rcond=None)[0]
    for _ in range(4):
        residual = flux-cs@coef
        scale = max(0.25, 1.4826*np.median(abs(residual-np.median(residual))))
        w = 1/np.maximum(1, abs(residual)/(1.5*scale))
        coef = np.linalg.lstsq(cs*np.sqrt(w[:, None]), flux*np.sqrt(w), rcond=None)[0]
    return {"pa_deg": float(np.rad2deg(np.arctan2(coef[1], coef[2]))%360),
            "amplitude_display_units": float(np.hypot(*coef[1:])),
            "azimuth_coverage": float(sum(valid)/len(valid))}


def measure():
    sky = Sky(Planets(last="2027-01-01"), json.loads((DATA/"full_fit.json").read_text())["gravity"]["params"])
    lon, c, s = json.loads((DATA/"stations.json").read_text())["Z10"]
    site = [c*np.cos(np.deg2rad(lon)), c*np.sin(np.deg2rad(lon)), s]
    result = {}
    for key, epoch, approx in FRAMES:
        path = CACHE / "baa" / (key+".jpg")
        _, _, anti, _, trailing = sky.at(Time(epoch, scale="utc").jd, site=np.zeros(3), with_trail=True)
        row = {"page": BASE+key+".html", "image_url": BASE+key+".jpg", "utc": epoch,
               "sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
               "antisolar_deg": float(anti[0] % 360), "trailing_deg": float(trailing[0] % 360)}
        result[key] = row
        if approx is None:
            row["status"] = "Olason target blends with a nearby star in the annotated inset; image marks north only"
            continue
        img = np.asarray(Image.open(path).convert("L"), dtype=float)
        mask, axis = stellar_trails(img)
        sm = gaussian_filter(img, 1)
        x, y = approx
        iy, ix = np.unravel_index(np.argmax(sm[y-3:y+4, x-3:x+4]), (7, 7))
        core = (x+int(ix)-3, y+int(iy)-3)
        row.update({"core_pixel_xy": core, "field_trail_axis_deg_from_image_x": axis,
                    "pixel_arcsec": 1.22, "orientation": "north up, east left, on-image compass"})
        profiles_out = []
        for lo, hi in [(8, 16), (16, 28), (28, 44), (44, 64)]:
            main = profiles(sm, mask, core, lo, hi)
            raw = profiles(sm, np.zeros_like(mask), core, lo, hi)
            if main is None:
                profiles_out.append({"r_pixels": [lo, hi], "eligible": False})
                continue
            controls = [profiles(sm, mask, (core[0]+i, core[1]+j), lo, hi)
                        for i in range(-210, 211, 70) for j in range(-210, 211, 70) if max(abs(i), abs(j))>=140]
            amps = [v["amplitude_display_units"] for v in controls if v is not None]
            limit = float(np.percentile(amps, 95))
            reliable = main["amplitude_display_units"] > limit and distance(raw["pa_deg"], main["pa_deg"]) <= 20
            profiles_out.append({"r_pixels": [lo, hi], **main, "unmasked_pa_deg": raw["pa_deg"],
                                 "n_control": len(amps), "control_amplitude_p95": limit, "eligible": bool(reliable)})
        row["annuli"] = profiles_out
        usable = [v["pa_deg"] for v in profiles_out if v["eligible"]]
        row["image_mask_good_annuli"] = len(usable)
        gaia_masks, registration = catalogue_mask(key, img, axis, core, sky, epoch, site)
        row["gaia"] = registration
        gaia_results = []
        for val in profiles_out:
            lo, hi = val["r_pixels"]
            fitted = [profiles(sm, (mask|m), core, lo, hi) for m in gaia_masks]
            good = all(v is not None and v["amplitude_display_units"] > val.get("control_amplitude_p95", np.inf)
                       for v in fitted)
            good = good and distance(fitted[0]["pa_deg"], fitted[1]["pa_deg"]) <= 20
            gaia_results.append({"r_pixels": [lo,hi], "two_mask_widths": fitted, "eligible": bool(good)})
        row["gaia_mask_annuli"] = gaia_results
        usable = [v["two_mask_widths"][0]["pa_deg"] for v in gaia_results if v["eligible"]]
        row["good_annuli"] = len(usable)
        cx, cy = core
        gy, gx = np.mgrid[cy-65:cy+66, cx-65:cx+66]
        saturated = (sm[cy-65:cy+66, cx-65:cx+66]>248) & (np.hypot(gx-cx,gy-cy) > 6)
        row["saturated_neighbour_within_measured_radius"] = bool(np.any(saturated & (np.hypot(gx-cx,gy-cy)<=64)))
        if len(usable)>=2 and max(distance(a,b) for a in usable for b in usable)<=30 and not row["saturated_neighbour_within_measured_radius"]:
            row["pa_deg"] = direction(usable)
            row["angle_from_antisolar_deg"] = distance(row["pa_deg"], row["antisolar_deg"])
            row["status"] = "angle_resolved"
        else:
            row["status"] = "saturated_neighbour" if row["saturated_neighbour_within_measured_radius"] else "insufficient_consistent_uncontaminated_annuli"
        print(key, row["status"], [(v.get("pa_deg"),v.get("unmasked_pa_deg"),v["eligible"]) for v in profiles_out],
              flush=True)
    april = result[FRAMES[-1][0]]
    passed = distance(april["pa_deg"], 99) <= 20 if "pa_deg" in april else None
    save("baa_tail_test.json", {"images": result, "april_within_20_of_99": passed})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=["download", "catalog", "measure"])
    {"download": download, "catalog": star_catalogue, "measure": measure}[parser.parse_args().stage]()
