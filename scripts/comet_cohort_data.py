"""Build the pre-registered comet sample and keep early and later coordinates in separate files."""

from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from datetime import date, timedelta
import gzip
import hashlib
import json
import math
import os
from pathlib import Path
import re

ROOT = Path(__file__).resolve().parents[1]
# COMET_COHORT_DIR points every cohort script at another frozen sample, such as the replication.
OUT = Path(os.environ.get("COMET_COHORT_DIR", ROOT / "results/comet_weighting"))
CACHE = ROOT / "tmp/comet_weighting"
LETTERS = "ABCDEFGHJKLMNOPQRSTUVWXY"
CATALOG = "https://ssd-api.jpl.nasa.gov/sbdb_query.api"
CATALOG_PARAMS = {"fields": "pdes,prefix,full_name,data_arc,n_obs_used", "sb-kind": "c", "sb-xfrag": "1"}


def save(path, value):
    body = json.dumps(value, indent=None if path.suffix == ".gz" else 2, allow_nan=False) + "\n"
    data = gzip.compress(body.encode(), mtime=0) if path.suffix == ".gz" else body.encode()
    temp = path.with_suffix(path.suffix + ".part")
    temp.write_bytes(data)
    temp.replace(path)


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()) if path.suffix == ".gz" else path.read_bytes())


def key(des):
    return hashlib.sha256(("comet-weighting-20261129|" + des).encode()).hexdigest()


def namefile(des):
    return des.replace("/", "").replace(" ", "_")


def packed(des):
    year, code = des[2:].split()
    half, second, cycle = re.fullmatch(r"([A-Y])([A-Z]?)([0-9]*)", code).groups()
    cycle = int(cycle or 0)
    base62 = "0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz"
    return f"K{year[-2:]}{half}{base62[cycle//10]}{cycle%10}{second or '0'}"


def halfmonth(des):
    year, name = des.split("/")[1].split()
    half = LETTERS.index(name[0])
    return date(int(year), 1+half//2, 1 if half%2 == 0 else 16)


def day(row):
    return date(int(row[15:19]), int(row[20:22]), int(float(row[23:32])))


def terrestrial_stations(text):
    stations = {}
    for line in text.splitlines():
        try:
            lon, c, s = float(line[4:13]), float(line[13:21]), float(line[21:30])
        except ValueError:
            continue
        if 0.95 < math.hypot(c, s) < 1.05 and line[:3].isalnum():
            stations[line[:3]] = [lon, c, s]
    return stations


def coverage(rows):
    dates = {day(r) for _, r in rows}
    return {"n": len(rows), "dates": len(dates), "groups": len({(day(r), r[77:80]) for _, r in rows}),
            "stations": len({r[77:80] for _, r in rows}), "span": (max(dates)-min(dates)).days if dates else 0}


def enough(c, limits):
    return all(c[k] >= value for k, value in zip(("n", "dates", "groups", "stations", "span"), limits))


def classify(des, lines, stations):
    rows, seen = [], set()
    cut = Counter()
    identity = packed(des)
    for i, r in enumerate(lines, 1):
        if r[5:12] != identity:
            cut["separate_component_or_designation"] += 1
            continue
        if len(r) != 80 or r[14] not in ("B", "C") or r[77:80] not in stations:
            cut["unsupported_observing_mode_or_site"] += 1
            continue
        try:
            d = day(r)
            h, m, s = map(float, r[32:44].split())
            dd, dm, ds = map(float, r[45:56].split())
            if not (0<=h<24 and 0<=m<60 and 0<=s<=60 and 0<=dd<=90 and 0<=dm<60 and 0<=ds<=60
                    and r[44] in "+-"):
                raise ValueError("sky coordinate bounds")
            signature = (d, float(r[23:32]), h*3600+m*60+s, (dd*3600+dm*60+ds)*(-1 if r[44]=="-" else 1), r[77:80])
        except (ValueError, OverflowError):
            cut["invalid_date_or_position"] += 1
            continue
        if d > date(2026,11,28):
            cut["after_snapshot_cutoff"] += 1
        elif signature in seen:
            cut["duplicate"] += 1
        else:
            rows.append((i, r))
            seen.add(signature)
    start = halfmonth(des)
    potential = [day(r) for _, r in rows if start <= day(r) < start + timedelta(days=30)]
    record = {"source_rows": len(lines), "usable_terrestrial_rows": len(rows), "filter_counts": dict(cut)}
    if not potential:
        return dict(record, status="no_anchor"), [], []
    anchor = min(potential)
    def window(low, high):
        return [(i,r) for i,r in rows if low <= (day(r)-anchor).days <= high]
    train, future = window(0,82), window(180,540)
    c0, c1, short = coverage(train), coverage(future), coverage(window(0,34))
    record.update(anchor=anchor.isoformat(), train=c0, test=c1, short=short,
                  short_eligible=enough(short, (25,6,8,2,20)))
    if not enough(c0, (40,10,14,3,50)):
        return dict(record, status="insufficient_early_coverage"), [], []
    if not enough(c1, (0,8,10,0,15)):
        return dict(record, status="insufficient_later_coverage"), [], []
    return dict(record, status="selected"), train, future


def session():
    import requests
    from requests.adapters import HTTPAdapter
    from urllib3.util.retry import Retry
    s = requests.Session()
    s.mount("https://", HTTPAdapter(max_retries=Retry(total=4, backoff_factor=1.5,
            status_forcelist=[429,500,502,503,504], allowed_methods=["GET"])))
    return s


def raw(des, s):
    from prepare_atlas_l5 import MPC
    path = CACHE / (namefile(des)+".obs.gz")
    if not path.exists():
        resp = s.get(MPC, params={"designation": des}, json={"desigs":[des], "output_format":["OBS80"]}, timeout=75)
        resp.raise_for_status()
        payload = resp.json()
        if not isinstance(payload, list) or len(payload)!=1 or "OBS80" not in payload[0]:
            raise ValueError(f"No MPC observation response for {des}: {str(payload)[:150]}")
        body = payload[0]["OBS80"]
        if body is None:
            raise ValueError(f"MPC returned a null observation list for {des}")
        lines = body.splitlines() if isinstance(body, str) else body
        if lines and not any(row[5:12]==packed(des) for row in lines):
            raise ValueError(f"Returned designation mismatch for {des} ({lines[0][:12]!r})")
        path.write_bytes(gzip.compress(("\n".join(lines)+"\n").encode(), mtime=0))
    return gzip.decompress(path.read_bytes()).decode().splitlines()


def main():
    from prepare_atlas_l5 import STATIONS
    CACHE.mkdir(parents=True, exist_ok=True)
    s = session()
    catpath, sitepath = CACHE/"catalog.json", CACHE/"stations.html"
    if not catpath.exists():
        resp=s.get(CATALOG, params=CATALOG_PARAMS, timeout=75)
        resp.raise_for_status()
        catpath.write_bytes(resp.content)
    if not sitepath.exists():
        resp=s.get(STATIONS, timeout=60)
        resp.raise_for_status()
        sitepath.write_bytes(resp.content)
    stations=terrestrial_stations(sitepath.read_text())
    cat=load(catpath)
    candidates={}
    for row in cat["data"]:
        des, prefix, full, arc, n = row
        if prefix=="C" and re.fullmatch(r"20(18|19|20|21|22|23) [A-HJ-Y][A-Z0-9]*",des or "") and int(arc or 0)>=180 and int(n or 0)>=40:
            candidates["C/"+des]={"name":full.strip(),"catalog_arc":int(arc),"catalog_positions":int(n)}

    def screen(era):
        client=session()
        screened, early, late = {}, {}, {}
        for des in sorted([d for d in candidates if (int(d[2:6])>=2021)==bool(era)], key=key):
            if len(early)>=48:
                screened[des]={**candidates[des],"status":"unprocessed_after_cap"}
                continue
            lines=raw(des,client)
            record, train, future=classify(des,lines,stations)
            screened[des]={**candidates[des],**record,"mpc_raw_sha256":hashlib.sha256(("\n".join(lines)+"\n").encode()).hexdigest()}
            if train:
                early[des], late[des]=train,future
            if len(screened)%10==0:
                print("era",era,"screened",len(screened),"selected",len(early),flush=True)
        return screened, early, late

    with ThreadPoolExecutor(2) as pool:
        parts=list(pool.map(screen,range(2)))
    roster, training, holdout=({k:v for part in parts for k,v in part[i].items()} for i in range(3))
    used={r[77:80] for data in (training,holdout) for rows in data.values() for _,r in rows}
    save(OUT/"roster.json",{"catalog_url":CATALOG,"catalog_params":CATALOG_PARAMS,
        "catalog_signature":cat["signature"],"catalog_response_sha256":hashlib.sha256(catpath.read_bytes()).hexdigest(),
        "station_table_sha256":hashlib.sha256(sitepath.read_bytes()).hexdigest(),"all_catalog_comets":len(cat["data"]),
        "candidates":roster,"selected":list(training)})
    save(OUT/"stations.json",{c:stations[c] for c in sorted(used)})
    save(OUT/"training.json.gz",training)
    save(OUT/"holdout.json.gz",holdout)
    print("Selected",len(training),"of",len(roster),Counter(r["status"] for r in roster.values()),flush=True)


if __name__=="__main__":
    main()
