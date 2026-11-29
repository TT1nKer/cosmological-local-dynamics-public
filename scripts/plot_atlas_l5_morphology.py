"""Display a real LCO comet cutout and the geometrical comparison to COBS reports."""

from datetime import datetime
import json
from pathlib import Path

from astropy.io import fits
from astropy.wcs import WCS
import matplotlib
matplotlib.use("Agg")
import matplotlib.dates as mdates
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
import numpy as np
from scipy.ndimage import map_coordinates


ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "results/atlas_l5"
frame = json.loads((DATA / "lco_selection.json").read_text())["selected"][0]
centroid = json.loads((DATA / "lco_measurements.json").read_text())["images"][0]
nights = json.loads((DATA / "cobs_tail_test.json").read_text())["night_angles"]
img, hdr = fits.getdata(DATA / frame["file"], header=True)
wcs = WCS(hdr).celestial
ra, dec = wcs.all_pix2world([centroid["source_pixel_xy_zero_based"]], 0)[0]
axis = np.linspace(-16, 16, 161)
east, north = np.meshgrid(axis, axis)
xy = wcs.all_world2pix(np.c_[ra + east.ravel()/3600/np.cos(np.deg2rad(dec)), dec + north.ravel()/3600], 0)
sample = map_coordinates(img, [xy[:, 1], xy[:, 0]], order=1).reshape(east.shape)
sky = np.nanmedian(img)
sigma = 1.4826*np.nanmedian(abs(img-sky))
with plt.rc_context({"font.family": "DejaVu Sans", "font.size": 10, "axes.spines.right": False,
                     "axes.spines.top": False, "axes.titlelocation": "left", "axes.titleweight": "bold"}):
    fig, (left, right) = plt.subplots(1, 2, figsize=(10.6, 4.4), layout="constrained",
                                    gridspec_kw={"width_ratios": [0.88, 1.35]})
    left.imshow(np.arcsinh((sample-sky)/(2*sigma)), origin="lower", cmap="gray", vmin=-0.6,
                vmax=np.nanpercentile(np.arcsinh((sample-sky)/(2*sigma)), 99.7),
                extent=(-16.1, 16.1, -16.1, 16.1))
    left.invert_xaxis()
    for r in (2.5, 6):
        left.add_patch(Circle((0,0), r, fill=False, lw=1, ls="--", color="#68dfce"))
    ang = np.deg2rad(frame["antisolar_pa_deg"])
    v = np.array([np.sin(ang), np.cos(ang)])
    left.annotate("", xy=13*v, xytext=7*v, arrowprops={"arrowstyle": "->", "color": "#ffbc62", "lw": 1.7})
    left.text(14.8, -13.5, "Away from Sun", color="#ffbc62", fontsize=9)
    left.set(xlabel="East offset (arcsec)", ylabel="North offset (arcsec)", title="LCO r-band image  ·  26 May 2025")
    dates = [datetime.fromisoformat(d) for d in nights]
    obs = [v["observed_deg"] for v in nights.values()]
    anti = [(v["antisolar_deg"]+180)%360-180 for v in nights.values()]
    trail = [v["trailing_deg"] for v in nights.values()]
    right.plot(dates, anti, color="#bd4c32", lw=2, label="Away from the Sun")
    right.plot(dates, trail, color="#365a8f", ls="--", lw=2, label="Opposite orbital velocity")
    right.scatter(dates, obs, color="#087b73", edgecolors="white", s=35, zorder=4, label="Reported outer tail")
    right.set(xlabel="2025 observation date (UTC)", ylabel="Position angle east of north (degrees)",
              title="Which direction did the visible tail point?")
    right.xaxis.set_major_formatter(mdates.DateFormatter("%b %d"))
    right.xaxis.set_major_locator(mdates.AutoDateLocator(minticks=4, maxticks=6))
    right.legend(loc="lower right", frameon=True, facecolor="white", edgecolor="none", fontsize=9)
    fig.savefig(ROOT / "figures/atlas_l5_morphology.png", dpi=180)
