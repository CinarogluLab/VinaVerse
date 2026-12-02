import math
import re
from dataclasses import dataclass, field

# forks rename the tag (VINAXB, …); idock and smina write their own lines
RESULT = re.compile(r"^REMARK (?:\w+ RESULT:|\s+TOTAL FREE ENERGY PREDICTED BY IDOCK:|minimizedAffinity)\s+(\S+)", re.M)
MODEL_START = re.compile(r"^MODEL\b", re.M)
ENDMDL_LINE = re.compile(r"^ENDMDL\b", re.M)


@dataclass
class Pose:
    energy: float          # kcal/mol, from "REMARK VINA RESULT" (a fork's renamed tag, idock's or smina's line)
    pdbqt: str             # the MODEL block text
    provenance: dict = field(default_factory=dict)


def read_poses(text: str) -> list[Pose]:
    """Parse Vina-family docked output: MODEL ... ENDMDL blocks with a REMARK <ENGINE> RESULT line."""
    poses = []
    starts = [m.start() for m in MODEL_START.finditer(text)]
    for i, start in enumerate(starts):
        end = starts[i + 1] if i + 1 < len(starts) else len(text)
        block = text[start:end]
        end_m = ENDMDL_LINE.search(block)
        if not end_m:
            raise ValueError(f"truncated MODEL block without ENDMDL: {block[:80]!r}")
        m = RESULT.search(block)
        if not m:
            raise ValueError(f"MODEL block without a RESULT remark: {block[:80]!r}")
        energy = float(m.group(1))
        if not math.isfinite(energy):
            raise ValueError(f"non-finite pose energy: {m.group(1)!r}")
        poses.append(Pose(energy, block))
    if not poses:
        raise ValueError("no MODEL blocks in docking output")
    return poses
