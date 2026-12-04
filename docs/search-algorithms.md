# Search Algorithms (`--search`)

Every search algorithm in `vv_core` can be combined with any scoring function and supports `--max_evals` for budget-matched comparisons.

| `--search` | Method | Ported from |
|---|---|---|
| `mc` | Vina Monte Carlo + BFGS | AutoDock Vina 1.2.7 |
| `aco` | Ant colony (`ACO_R`, `MMAS`) | [Vina-ACO](https://cinaroglulab.github.io/Vina-ACO/) |
| `qvina2` | QuickVina 2: search-history pruning | QuickVina 2 |
| `qvinaw` | QuickVina-W: shared octree search history | QuickVina-W |
| `gwo` | Grey wolf optimizer | GWOVina |
| `pso` | Particle swarm optimization | PSOVina |
| `pso2ls` | PSO + two-stage local search | PSOVina2LS |
| `rdpso` | Random-drift PSO | RDPSOVina |
| `mpso` | Multi-swarm cooperative PSO (`--exhaustiveness` ≥ 2) | MPSOVina |
| `empso` | Multi-species PSO | EMPSOVina |
| `fwa` | Fireworks algorithm | FWAVina |
| `fwa_fixed` | FWAVina with generation-local spark ranking (experimental) | FWAVina |
| `koto` | L-SHADE differential evolution + Adam | AutoDock Koto |
| `firefly` | Firefly algorithm | FireflyVina2LS |
| `firefly_fixed` | FireflyVina2LS with reachable torsion moves | FireflyVina2LS |
| `idock` | idock Monte Carlo + BFGS (`--exhaustiveness` = tasks, default 2048) | idock |

## Determinism Notes

- Independent-chain searches are deterministic across `--cpu` for a given seed and build.
- Shared-history `qvinaw` and shared-RNG `firefly` interleave non-deterministically for `--cpu > 1`; use `--cpu 1` for bit-exact reference runs.
