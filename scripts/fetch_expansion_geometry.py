"""Fetch or verify the published DESI DR2 and Pantheon+ inputs at pinned revisions."""
from hashlib import sha256
import json
from pathlib import Path
from urllib.request import urlopen

ROOT = Path(__file__).resolve().parents[1]
CACHE = ROOT / "tmp/expansion_geometry"
MANIFEST = ROOT / "results/physical_history_audit/geometry_inputs.json"


def verify_inputs(download=False):
    CACHE.mkdir(exist_ok=True, parents=True)
    for name, record in json.loads(MANIFEST.read_text()).items():
        path = CACHE / name
        if download and not path.exists():
            with urlopen(record['url'], timeout=90) as stream:
                data = stream.read()
        else:
            data = path.read_bytes()
        if len(data)!=record['bytes'] or sha256(data).hexdigest()!=record['sha256']:
            raise ValueError(f"Version or checksum mismatch for {name}")
        if not path.exists():
            path.write_bytes(data)


if __name__ == "__main__":
    verify_inputs(download=True)
