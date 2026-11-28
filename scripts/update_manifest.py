"""Record hashes of project artifacts, excluding temporary inputs and caches."""
from pathlib import Path
import hashlib,json

ROOT=Path(__file__).resolve().parents[1]
DIRECTORIES=["src","scripts","tests","docs","references","results","figures","output"]
FILES=["README.md","pyproject.toml","requirements-lock.txt",".gitignore"]

paths=[ROOT/f for f in FILES]
for folder in DIRECTORIES:
    paths.extend(p for p in (ROOT/folder).rglob("*") if p.is_file()
                 and "__pycache__" not in p.parts and not p.name.endswith(".pyc"))
manifest={}
for path in sorted(paths):
    content=path.read_bytes()
    manifest[str(path.relative_to(ROOT))]={"sha256":hashlib.sha256(content).hexdigest(),
                                          "bytes":len(content)}
(ROOT/"artifact_manifest.json").write_text(json.dumps(manifest,indent=2)+"\n")
print(f"Recorded {len(manifest)} artifact hashes")
