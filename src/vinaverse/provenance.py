import functools
import hashlib
from pathlib import Path


@functools.lru_cache(maxsize=256)
def _sha256_cached(resolved: str, mtime_ns: int, size: int) -> str:
    h = hashlib.sha256()
    with open(resolved, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def sha256(path) -> str:
    p = Path(path).resolve()
    st = p.stat()
    return _sha256_cached(str(p), st.st_mtime_ns, st.st_size)


def record(engine: str, commit: str, *, inputs: dict, **fields) -> dict:
    """Run metadata. `inputs` maps role -> path; each is stored as its sha256."""
    return {"engine": engine, "commit": commit, **fields,
            "inputs": {role: sha256(p) for role, p in inputs.items()}}
