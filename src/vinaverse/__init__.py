from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parents[2]


def registry() -> dict:
    return yaml.safe_load((ROOT / "engines.yaml").read_text())
