import re
from dataclasses import dataclass, field

# forks rename the tag (VINAXB, …); idock and smina write their own lines
RESULT = re.compile(r"^REMARK (?:\w+ RESULT:|\s+TOTAL FREE ENERGY PREDICTED BY IDOCK:|minimizedAffinity)\s+(\S+)", re.M)


@dataclass
class Pose:
    energy: float          # kcal/mol, from "REMARK VINA RESULT" (a fork's renamed tag, idock's or smina's line)
    pdbqt: str             # the MODEL block text
    provenance: dict = field(default_factory=dict)


def read_poses(text: str) -> list[Pose]:
    """Parse Vina-family docked output: MODEL ... ENDMDL blocks with a REMARK <ENGINE> RESULT line."""
    poses = []
    for block in text.split("MODEL")[1:]:
        m = RESULT.search(block)
        if not m:
            raise ValueError(f"MODEL block without a RESULT remark: {block[:80]!r}")
        poses.append(Pose(float(m.group(1)), "MODEL" + block))
    if not poses:
        raise ValueError("no MODEL blocks in docking output")
    return poses
