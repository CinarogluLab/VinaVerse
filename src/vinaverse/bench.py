"""Benchmark: every vv_core --search against the CPU oracle it was ported from, on a prepared dataset.

  python -m vinaverse.bench run    [--dataset DIR] [--methods mc,gwo,...] [--seeds 1,2,3] [--limit N] [--jobs J] OUT.jsonl
  python -m vinaverse.bench report OUT.jsonl

`run` docks every (complex, method, side = core | oracle, seed) with cpu=1 and appends one JSON line per run
(top-pose energy, symmetry-corrected heavy-atom RMSD to the crystal ligand, wall time, the search's energy+gradient
evaluations for the core (unmodified oracles can't count theirs), provenance). Runs already
in OUT are skipped, so an interrupted run resumes. `report` gives per method and side the top-pose success rate
(RMSD <= 2 Å; a complex scores the fraction of its seeds that succeed) over the complexes both sides finished,
with N and a bootstrap 95% CI over complexes. Search parity holds when the core rate lies in the
oracle's CI and the paired per-complex difference CI is within tolerance.
"""
import argparse
import hashlib
import importlib
import json
import time
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, wait
from pathlib import Path

import numpy as np

from vinaverse import ROOT, core

DATASET = ROOT / "benchmarks/data/posebusters/prepared"
SUCCESS = 2.0  # Å
# --search: (core settings, oracle module); core settings match the oracle's defaults (as tests/test_core.py)
METHODS = {
    "mc": ({"exhaustiveness": 8}, "autodock_vina"),
    "aco": ({"exhaustiveness": 1, "args": ["--aco_variant", "acor", "--aco_preset", "balanced"]}, "vina_aco"),
    "qvina2": ({"exhaustiveness": 8}, "qvina"),
    "qvinaw": ({"exhaustiveness": 8}, "qvina_w"),
    "gwo": ({"exhaustiveness": 8}, "gwovina"),
    "pso": ({"exhaustiveness": 8}, "psovina"),
    "pso2ls": ({"exhaustiveness": 8}, "psovina2ls"),
    "rdpso": ({"exhaustiveness": 8}, "rdpsovina"),
    "mpso": ({"exhaustiveness": 8}, "mpsovina"),
    "fwa": ({"exhaustiveness": 8}, "fwavina"),
    "koto": ({"exhaustiveness": 8}, "autodock_koto"),
    "empso": ({"exhaustiveness": 8}, "empsovina"),
    "idock": ({"exhaustiveness": 2048}, "idock"),  # idock --tasks default
    "firefly": ({"exhaustiveness": 8}, "fireflyvina2ls"),
}


def pose_rmsd(pose_pdbqt: str, complex_dir: Path) -> float:
    """Symmetry-corrected heavy-atom RMSD (Å, no alignment) of a docked MODEL block to the crystal ligand.
    Atoms are mapped back by PDBQT serial through atoms.json (benchmarks/posebusters/prepare.py)."""
    from rdkit import Chem
    from rdkit.Chem import rdMolAlign
    from rdkit.Geometry import Point3D
    atoms = {int(k): v for k, v in json.loads((complex_dir / "atoms.json").read_text()).items()}
    mol = Chem.MolFromMolFile(str(complex_dir / "start.sdf"))
    conf = mol.GetConformer()
    seen = set()
    for line in pose_pdbqt.splitlines():
        if line.startswith(("ATOM", "HETATM")) and int(line[6:11]) in atoms:
            i = atoms[int(line[6:11])]
            conf.SetAtomPosition(i, Point3D(float(line[30:38]), float(line[38:46]), float(line[46:54])))
            seen.add(i)
    if len(seen) != mol.GetNumAtoms():
        raise ValueError(f"{complex_dir.name}: docked pose has {len(seen)} of {mol.GetNumAtoms()} heavy atoms")
    crystal = Chem.MolFromMolFile(str(complex_dir / "crystal.sdf"))
    return rdMolAlign.CalcRMS(mol, crystal)


def _run_fingerprint(dataset: Path, method: str, side: str) -> str:
    settings, oracle = METHODS[method]
    payload = json.dumps({"dataset": str(dataset.resolve()), "method": method, "side": side,
                          "settings": settings, "oracle": oracle}, sort_keys=True).encode()
    return hashlib.sha256(payload).hexdigest()[:16]


def run_one(complex_dir: str, method: str, side: str, seed: int, fingerprint: str | None = None) -> dict:
    d = Path(complex_dir)
    box = json.loads((d / "box.json").read_text())
    args = (d / "receptor.pdbqt", d / "ligand.pdbqt", box["center"], box["size"])
    settings, oracle = METHODS[method]
    t0 = time.perf_counter()
    if side == "core":
        poses = core.dock(*args, seed=seed, search=method, **settings)
    else:
        poses = importlib.import_module(f"vinaverse.oracles.{oracle}").dock(*args, seed=seed)
    wall = time.perf_counter() - t0
    row = {"complex": d.name, "method": method, "side": side, "seed": seed, "energy": poses[0].energy,
           "rmsd": pose_rmsd(poses[0].pdbqt, d), "wall_s": round(wall, 3),
           "evaluations": poses[0].provenance.get("energy_evaluations"),  # core only: the oracles have no counter
           "provenance": poses[0].provenance}
    if fingerprint is not None:
        row["fingerprint"] = fingerprint
    return row


def run(dataset: Path, methods, seeds, limit, jobs, out: Path):
    complexes = sorted(p for p in dataset.iterdir() if (p / "box.json").is_file())[:limit]
    fps = {(m, s): _run_fingerprint(dataset, m, s) for m in methods for s in ("core", "oracle")}
    done = set()
    if out.is_file():
        for r in read_rows(out, repair=True):
            key = (r["complex"], r["method"], r["side"], r["seed"])
            expected_fp = fps.get((r["method"], r["side"]))
            if expected_fp and "fingerprint" in r and r["fingerprint"] != expected_fp:
                raise ValueError(f"Resume conflict for {key}: existing fingerprint {r['fingerprint']} != {expected_fp}. Use a new output file.")
            done.add(key)
    todo = [(str(c), m, s, k, fps[m, s]) for c in complexes for m in methods for s in ("core", "oracle") for k in seeds
            if (c.name, m, s, k) not in done]
    print(f"{len(complexes)} complexes, {len(todo)} runs to do ({len(done)} done) with {jobs} jobs", flush=True)
    max_in_flight = max(jobs * 4, 16)
    pending_iter = iter(todo)
    completed = 0
    with ProcessPoolExecutor(jobs) as pool, out.open("a") as f:
        in_flight = {}
        while len(in_flight) < max_in_flight:
            t = next(pending_iter, None)
            if t is None:
                break
            in_flight[pool.submit(run_one, *t)] = t
        while in_flight:
            finished, _ = wait(in_flight, return_when=FIRST_COMPLETED)
            for fut in finished:
                t = in_flight.pop(fut)
                completed += 1
                try:
                    row = fut.result()
                except Exception as e:  # a failed run is recorded, not retried silently; report counts it
                    c, m, s, k, fp = t
                    row = {"complex": Path(c).name, "method": m, "side": s, "seed": k, "fingerprint": fp, "error": f"{type(e).__name__}: {e}"[:500]}
                f.write(json.dumps(row) + "\n")
                f.flush()
                if completed % 50 == 0 or completed == len(todo):
                    print(f"{completed}/{len(todo)}", flush=True)
                nxt = next(pending_iter, None)
                if nxt is not None:
                    in_flight[pool.submit(run_one, *nxt)] = nxt


def read_rows(out: Path, repair=False) -> list[dict]:
    """JSONL rows. A truncated last line (a run killed mid-write) is dropped, and with `repair` cut from the
    file so appending resumes on a clean line; a bad line anywhere else is corruption and raises."""
    text = out.read_text()
    lines = text.splitlines()
    try:
        rows = [json.loads(l) for l in lines]
    except json.JSONDecodeError:
        rows = [json.loads(l) for l in lines[:-1]]
        if repair:
            out.write_text("".join(l + "\n" for l in lines[:-1]))
        return rows
    if repair and text and not text.endswith("\n"):
        with out.open("a") as f:
            f.write("\n")
    return rows


def bootstrap_ci(values, n=10000, seed=0):
    """Percentile 95% CI of the mean, resampling complexes."""
    v = np.asarray(values, float)
    means = np.random.default_rng(seed).choice(v, (n, len(v))).mean(1)
    return float(np.percentile(means, 2.5)), float(np.percentile(means, 97.5))


def report(out: Path):
    rows = read_rows(out)
    print(f"| method | N | core success | core 95% CI | oracle success | oracle 95% CI | core in oracle CI | "
          f"paired Δ 95% CI | median wall s core / oracle | failed runs |\n|---|---|---|---|---|---|---|---|---|---|")
    for method in METHODS:
        mine = [r for r in rows if r["method"] == method]
        if not mine:
            continue
        res = {(r["side"], r["complex"], r["seed"]): r for r in mine if "error" not in r}  # one row per run key
        failed = len({(r["side"], r["complex"], r["seed"]) for r in mine} - set(res))
        seeds = sorted({r["seed"] for r in mine})
        both = sorted({c for (_, c, _) in res if all((s, c, k) in res for s in ("core", "oracle") for k in seeds)})
        if not both:  # every complex has a failed or missing run: still listed, with its failure count
            print(f"| {method} | 0 × {len(seeds)} seeds | – | – | – | – | – | – | – | {failed} |")
            continue
        rate = {s: [np.mean([res[s, c, k]["rmsd"] <= SUCCESS for k in seeds]) for c in both] for s in ("core", "oracle")}
        ci = {s: bootstrap_ci(rate[s]) for s in rate}
        diff_ci = bootstrap_ci(np.asarray(rate["core"]) - np.asarray(rate["oracle"]))
        wall = {s: np.median([res[s, c, k]["wall_s"] for c in both for k in seeds]) for s in rate}
        inside = ci["oracle"][0] <= np.mean(rate["core"]) <= ci["oracle"][1]
        print(f"| {method} | {len(both)} × {len(seeds)} seeds | {np.mean(rate['core']):.3f} | "
              f"{ci['core'][0]:.3f}–{ci['core'][1]:.3f} | {np.mean(rate['oracle']):.3f} | "
              f"{ci['oracle'][0]:.3f}–{ci['oracle'][1]:.3f} | {'yes' if inside else 'NO'} | "
              f"{diff_ci[0]:+.3f}–{diff_ci[1]:+.3f} | "
              f"{wall['core']:.1f} / {wall['oracle']:.1f} | {failed} |")


def main(argv=None):
    ap = argparse.ArgumentParser(prog="python -m vinaverse.bench")
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("run")
    r.add_argument("out", type=Path)
    r.add_argument("--dataset", type=Path, default=DATASET)
    r.add_argument("--methods", default=",".join(METHODS))
    r.add_argument("--seeds", default="1,2,3")
    r.add_argument("--limit", type=int)
    r.add_argument("--jobs", type=int, default=1)
    sub.add_parser("report").add_argument("out", type=Path)
    a = ap.parse_args(argv)
    if a.cmd == "run":
        methods = list(dict.fromkeys(a.methods.split(",")))  # duplicates would schedule a run key twice
        unknown = set(methods) - set(METHODS)
        if unknown:
            ap.error(f"unknown methods {sorted(unknown)}; known: {', '.join(METHODS)}")
        run(a.dataset, methods, list(dict.fromkeys(int(s) for s in a.seeds.split(","))), a.limit, a.jobs, a.out)
    else:
        report(a.out)


if __name__ == "__main__":
    main()
