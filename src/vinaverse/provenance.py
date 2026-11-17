import hashlib
from pathlib import Path


def sha256(path) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def record(engine: str, commit: str, *, inputs: dict, **fields) -> dict:
    """Run metadata (CONTRIBUTING.md §5). `inputs` maps role → path; each is stored as its sha256."""
    return {"engine": engine, "commit": commit, **fields,
            "inputs": {role: sha256(p) for role, p in inputs.items()}}
