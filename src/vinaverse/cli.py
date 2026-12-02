"""`vv` command line: `vv registry check` (engines.yaml schema validation) and `vv bench run|report ...`
(forwarded to vinaverse.bench)."""
import argparse
import sys

from vinaverse import registry

STATUSES = {"unverified", "pinned", "oracle"}


def entry_problems(name: str, e: dict, method: bool) -> list[str]:
    """Rule violations of one engines.yaml entry (empty list = fine)."""
    out = [f"{name}: missing {k}" for k in ("url", "commit", "license", "doi", "status") if k not in e]
    if e.get("status") not in STATUSES:
        out.append(f"{name}: status {e.get('status')!r} not in {sorted(STATUSES)}")
    elif e["status"] != "unverified" and not (e.get("url") and e.get("commit") and e.get("license")):
        out.append(f"{name}: status {e['status']} needs url, commit and license")
    if method and e.get("kind") not in {"search", "scoring", "both"}:
        out.append(f"{name}: kind {e.get('kind')!r} not in search/scoring/both")
    if method and "gpu_route" in e and e.get("gpu_route") not in {"upstream", "port"}:
        out.append(f"{name}: gpu_route {e.get('gpu_route')!r} not in upstream/port")
    return out


def registry_problems(reg=None) -> list[str]:
    reg = reg or registry()
    problems = [p for name, e in reg.get("methods", {}).items() for p in entry_problems(name, e, True)]
    problems += [p for name, e in reg.get("gpu_engines", {}).items() for p in entry_problems(name, e, False)]
    return problems


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    if argv[:1] == ["bench"]:
        from vinaverse import bench
        return bench.main(argv[1:])
    ap = argparse.ArgumentParser(prog="vv")
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("registry").add_argument("action", choices=["check"])
    sub.add_parser("bench", help="vv bench run|report ... (see python -m vinaverse.bench -h)")
    ap.parse_args(argv)
    problems = registry_problems()
    for p in problems:
        print(p)
    reg = registry()
    n_gpu = len(reg.get("gpu_engines", {}))
    gpu_note = f", {n_gpu} GPU engines" if n_gpu else ""
    print(f"{len(reg.get('methods', {}))} methods{gpu_note}: "
          + ("OK" if not problems else f"{len(problems)} problem(s)"))
    return 1 if problems else 0


if __name__ == "__main__":
    sys.exit(main())
