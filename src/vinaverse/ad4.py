"""AutoDock4.2 affinity maps for `--scoring ad4` (Vina 1.2 reads AD4 maps; it can't compute them).

AutoGrid4 (GPL, bioconda `autogrid`) runs as a separate program from the `vz-ad4` conda env, never linked into core.
GPF as AutoDockTools' prepare_gpf4.py defaults: spacing 0.375 Å, smooth 0.5, distance-dependent dielectric
-0.1465, AutoGrid's built-in AD4.1 parameters. Receptor charges come from its PDBQT (Meeko's templates; Open Babel `-xr -p 7.4` writes zeros).
"""
import math
import os
import shutil
import subprocess
from pathlib import Path

SPACING = 0.375  # Å


def autogrid() -> Path:
    exe = os.environ.get("VV_AUTOGRID") or shutil.which("autogrid4") or \
        str(Path(os.environ.get("CONDA_EXE", "conda")).resolve().parents[1] / "envs/vz-ad4/bin/autogrid4")
    if not Path(exe).is_file():
        raise FileNotFoundError("autogrid4 not found: `mamba create -n vz-ad4 -c conda-forge -c bioconda autogrid` "
                                "or set VV_AUTOGRID")
    return Path(exe)


def ad_types(pdbqt) -> list[str]:
    """AutoDock atom types (from column 78) needing a map, in file order of first appearance. As core's
    ad4cache::read: Meeko's macrocycle carbons CG0-CG3 use the C map, the G0-G3 ring-closure dummies none."""
    seen = {}
    for line in Path(pdbqt).read_text().splitlines():
        if line.startswith(("ATOM", "HETATM")):
            t = line[77:].split()[0]
            if t in ("G0", "G1", "G2", "G3"):
                continue
            seen.setdefault("C" if t in ("CG0", "CG1", "CG2", "CG3") else t, None)
    return list(seen)


def maps(receptor, ligand, center, size, out_dir) -> str:
    """Write <out_dir>/receptor.{<type>,e,d}.map for the ligand's atom types; returns the --maps prefix.
    center/size in Å; npts rounded up to cover `size`, even as AutoGrid requires."""
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    charges = [float(l[70:76]) for l in Path(receptor).read_text().splitlines() if l.startswith(("ATOM", "HETATM"))]
    if not any(charges):  # AD4 electrostatics/desolvation need them; never invent charges silently
        raise ValueError(f"{receptor}: no partial charges (columns 71-76 all zero); AD4 needs a charged receptor "
                         "PDBQT, e.g. Meeko `mk_prepare_receptor.py --read_pdb rec.pdb -o rec -p` (Open Babel's\n"
                         "`-xr -p 7.4` writes zero charges)")
    shutil.copy(receptor, out / "receptor.pdbqt")
    npts = [2 * math.ceil(s / SPACING / 2) for s in size]
    lig = ad_types(ligand)
    gpf = "\n".join([
        "npts {} {} {}".format(*npts),
        "gridfld receptor.maps.fld",
        f"spacing {SPACING}",
        "receptor_types " + " ".join(ad_types(out / "receptor.pdbqt")),
        "ligand_types " + " ".join(lig),
        "receptor receptor.pdbqt",
        "gridcenter {:.3f} {:.3f} {:.3f}".format(*center),
        "smooth 0.5",
        *[f"map receptor.{t}.map" for t in lig],
        "elecmap receptor.e.map",
        "dsolvmap receptor.d.map",
        "dielectric -0.1465",
    ]) + "\n"
    (out / "receptor.gpf").write_text(gpf)
    proc = subprocess.run([str(autogrid()), "-p", "receptor.gpf", "-l", "receptor.glg"], cwd=out,
                          capture_output=True, text=True)
    if proc.returncode != 0 or not (out / "receptor.e.map").is_file():
        log = (out / "receptor.glg").read_text()[-1500:] if (out / "receptor.glg").is_file() else proc.stderr
        raise RuntimeError(f"autogrid4 failed:\n{log}")
    return str(out / "receptor")
