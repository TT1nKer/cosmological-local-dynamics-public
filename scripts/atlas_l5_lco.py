"""Select public LCO frames and measure calibrated comet cutouts in angular apertures."""

import argparse
from collections import defaultdict
import hashlib
import json

from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS
import erfa
import numpy as np
import requests

from atlas_l5_images import SEASONS, Sky
from atlas_l5_orbit import CACHE, DATA, DAY, Planets
from fit_atlas_l5 import save
from measure_atlas_l5_images import measure_array, summary


FRAMES = "https://archive-api.lco.global/frames/"


def select():
    session = requests.Session()
    selected, seasons = [], []
    for begin, end in SEASONS:
        params = {"OBJECT": "C/2024 L5", "start": begin, "end": end, "RLEVEL": 91, "limit": 100}
        rows = []
        url = FRAMES
        while url:
            response = session.get(url, params=params, timeout=60)
            response.raise_for_status()
            page = response.json()
            rows.extend(page["results"])
            url, params = page.get("next"), None
        rows = [x for x in rows if begin <= x["DATE_OBS"][:10] < end and x["RLEVEL"] == 91
                and x["OBJECT"].upper().replace(" ", "") == "C/2024L5"
                and x["L1PUBDAT"][:10] <= "2026-11-29"]
        nights = defaultdict(list)
        for r in rows:
            if r["FILTER"].lower() in ("g", "r", "gp", "rp", "sdss-g", "sdss-r"):
                nights[r["DATE_OBS"][:10]].append(r)
        dates = sorted(nights)
        seasons.append({"begin": begin, "end_exclusive": end, "public_targeted_frames": len(rows),
                        "filters": sorted(r["FILTER"] for r in rows), "gr_nights": dates})
        for i in np.rint(np.linspace(0, max(len(dates)-1, 0), min(12, len(dates)))).astype(int):
            selected.extend(sorted(nights[dates[i]], key=lambda r: (-r["EXPTIME"], r["DATE_OBS"]))[:2])
    return seasons, selected


def crop(sky, r):
    cache = CACHE / "lco"
    cache.mkdir(exist_ok=True, parents=True)
    path = cache / r["filename"]
    if not path.exists():
        response = requests.get(r["url"], timeout=120, stream=True)
        response.raise_for_status()
        with path.open("wb") as target:
            for chunk in response.iter_content(1024*1024):
                target.write(chunk)
    v = r["version_set"][-1]
    with path.open("rb") as handle:
        if hashlib.file_digest(handle, "md5").hexdigest() != v["md5"]:
            raise ValueError(f"LCO integrity check failed for {r['id']}")
    name = f"lco_{r['id']}_cutout.fits"
    with fits.open(path) as hdus:
        sci = hdus["SCI"]
        hdr = sci.header
        site = erfa.gd2gc(1, np.deg2rad(hdr["LONGITUD"]), np.deg2rad(hdr["LATITUDE"]),
                          hdr["HEIGHT"]) / 6378140
        jd = Time(hdr["DATE-OBS"], scale="utc").jd + hdr["EXPTIME"] / (2*DAY)
        ra, dec, pa, dist = (float(a[0]) for a in sky.at(jd, site))
        wcs = WCS(hdr).celestial
        x, y = np.rint(wcs.all_world2pix([[ra, dec]], 0)[0]).astype(int)
        radius = int(np.ceil(95/hdr["PIXSCALE"]))
        ys, xs = slice(y-radius, y+radius+1), slice(x-radius, x+radius+1)
        if y-radius < 0 or x-radius < 0 or y+radius >= sci.shape[0] or x+radius >= sci.shape[1]:
            raise ValueError("Target cutout exceeds image boundary")
        img = sci.section[ys, xs].copy()
        img[hdus["BPM"].section[ys, xs] != 0] = np.nan
        local = wcs.slice((ys, xs)).to_header(relax=True)
        for k in ("GAIN", "SATURATE", "PIXSCALE", "L1FWHM", "DATE-OBS", "EXPTIME", "FILTER", "SITEID"):
            local[k] = hdr[k]
        local["ORIGIN"] = "Las Cumbres Observatory"
        local["PARENT"] = r["filename"]
        fits.PrimaryHDU(img, header=local).writeto(DATA / name, overwrite=True)
        cat = hdus["CAT"].data
        sn = np.divide(cat["flux"], cat["fluxerr"], out=np.zeros(len(cat)), where=cat["fluxerr"]>0)
        # BANZAI may truncate the source catalogue above five sigma. Estimate
        # the five-sigma flux from the faint, well-measured catalogue sources
        # using their measured variance, including source Poisson noise.
        faint = (sn>=8) & (sn<=15) & (cat["flag"]==0) & np.isfinite(cat["mag"]) & (cat["flux"]>0)
        gain = float(hdr["GAIN"])
        skyvar = cat["fluxerr"][faint]**2 - cat["flux"][faint]/gain
        usable = skyvar > 0
        counts_5 = (25/gain + np.sqrt((25/gain)**2 + 100*skyvar[usable]))/2
        m5 = cat["mag"][faint][usable] + 2.5*np.log10(cat["flux"][faint][usable]/counts_5)
        return {"id": r["id"], "night": r["DATE_OBS"][:10], "file": name, "parent": r["filename"],
                "parent_md5": v["md5"], "source": FRAMES + str(r["id"]) + "/",
                "project": r["PROPID"], "site": r["SITEID"], "filter": r["FILTER"],
                "jd_utc_mid": jd, "ra": ra, "dec": dec, "antisolar_pa_deg": pa, "distance_au": dist,
                "seeing_arcsec": hdr["L1FWHM"], "pixel_arcsec": hdr["PIXSCALE"],
                "catalog_sources_for_depth": len(m5),
                "empirical_limiting_mag": float(np.median(m5)) if len(m5) else None}


def measure(rows):
    nights = defaultdict(list)
    outputs = []
    for row in rows:
        img, hdr = fits.getdata(DATA / row["file"], header=True)
        scale = row["pixel_arcsec"]
        if row["seeing_arcsec"] > 4 or row["empirical_limiting_mag"] is None or row["empirical_limiting_mag"] < 19:
            value = {"status": "seeing_or_catalog_depth"}
        else:
            value = measure_array(img.astype(float), WCS(hdr).celestial, hdr, row, scale,
                                  (2.5/scale, 6/scale))
        outputs.append({"id": row["id"], **value})
        if value["status"] == "accepted":
            nights[row["night"]].append([value["along_arcsec"], value["perpendicular_arcsec"]])
    nightly = {d: np.mean(v, axis=0).tolist() for d, v in sorted(nights.items())}
    save("lco_measurements.json", {"images": outputs, "nightly": nightly, "all": summary(list(nightly.values()))})
    print(outputs, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=["prepare", "measure"])
    args = parser.parse_args()
    if args.stage == "prepare":
        seasons, rows = select()
        state = json.loads((DATA / "full_fit.json").read_text())["gravity"]["params"]
        sky = Sky(Planets(last="2027-01-01"), state)
        save("lco_selection.json", {"seasons": seasons, "selected": [crop(sky, r) for r in rows]})
    else:
        measure(json.loads((DATA / "lco_selection.json").read_text())["selected"])
