import os
from pathlib import Path

import yaml

ROOT = Path(os.environ["VINAVERSE_ROOT"]).resolve() if "VINAVERSE_ROOT" in os.environ else Path(__file__).resolve().parents[2]


def registry() -> dict:
    path = ROOT / "engines.yaml"
    if not path.is_file():
        raise FileNotFoundError(
            f"{path} not found. Run from a VinaVerse source checkout or set VINAVERSE_ROOT."
        )
    return yaml.safe_load(path.read_text())
