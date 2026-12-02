# VinaVerse

**The AutoDock Vina family of docking methods in one engine, each port checked against the original program.**

Dozens of programs fork AutoDock Vina. Almost every one of them changes either the **search algorithm**
(particle swarm, grey wolf, fireworks, differential evolution, ant colony, a cheaper local search…) or the
**scoring function** (halogen bonds, sulfur σ-holes, carbohydrate torsions, re-fitted weights…), but each ships as
its own fork of an old Vina release. They are hard to compare: different Vina bases, different defaults, different
random-number handling.

`vv_core` merges them into one program built on AutoDock Vina, where the search algorithm and the scoring
function are chosen independently:

```bash
vv_core --receptor rec.pdbqt --ligand lig.pdbqt --center_x 15.2 --center_y 53.9 --center_z 16.9 \
        --size_x 20 --size_y 20 --size_z 20 --seed 42 \
        --search gwo --scoring vinardo --out poses.pdbqt
```





## Search algorithms (`--search`)

| `--search` | Method | Ported from | 
|---|---|---|
| `mc` | Vina Monte Carlo + BFGS | AutoDock Vina 1.2.7 | 
| `aco` | Ant colony (ACO_R, MMAS) | Vina-ACO | 
| `qvina2` | QuickVina 2: search-history pruning | QuickVina 2 | 
| `qvinaw` | QuickVina-W: history shared by all chains (octree) | QuickVina-W | 
| `gwo` | Grey wolf optimiser | GWOVina |
| `pso` | Particle swarm | PSOVina | 
| `pso2ls` | PSO + two-stage local search | PSOVina2LS | 
| `rdpso` | Random-drift PSO | RDPSOVina | 
| `mpso` | Multi-swarm cooperative PSO (`--exhaustiveness` ≥ 2) | MPSOVina | 
| `empso` | Multi-species PSO | EMPSOVina | 
| `fwa` | Fireworks algorithm | FWAVina | 
| `fwa_fixed` | FWAVina with generation-local spark ranking (experimental) | FWAVina | 
| `koto` | L-SHADE differential evolution + Adam | AutoDock Koto | 
| `firefly` | Firefly algorithm | FireflyVina2LS | 
| `firefly_fixed` | FireflyVina2LS with its torsion moves reachable | FireflyVina2LS | 
| `idock` | idock Monte Carlo + BFGS (`--exhaustiveness` = tasks, default 2048) | idock | 


## Scoring functions (`--scoring`)

| `--scoring` | Change | From | 
|---|---|---|
| `vina` | Vina 1.2.7 | AutoDock Vina | 
| `vinardo` | Vinardo as implemented in Vina 1.2.7 | AutoDock Vina | 
| `ad4` | AutoDock4.2 on AutoGrid4 maps (`--maps`) | AutoDock Vina | 
| `vinardo_smina` | smina's Vinardo (differs from Vina 1.2.7's) | smina | 
| `mvina` | Vina with mvina's re-fitted weights | mvina | 
| `dkoes_scoring`, `dkoes_fast` | smina's built-in scoring functions | smina | 
| `glycotorch` | + GlycoTorch-Vina's GAG linkage CHI energy | GlycoTorch-Vina | 
| `vina_carb` | + Vina-Carb's glycosidic CHI energy | Vina-Carb |
| `vina_xbsh` | + halogen bond (XBSF) and sulfur σ-hole | vinaXB + vinaSH | 
| `vina_xb` | + the halogen-bond terms alone | vinaXB | 
| `vinaSH` | + the sulfur σ-hole term alone | vinaSH | 
| `lin_f9` | Lin_F9: nine linear terms, two mid-range gauss terms (metal-containing systems are currently rejected) | Lin_F9 | 


`ad4` needs AutoGrid 4.2.7 and a **charged** receptor (prepare it with Meeko; Open Babel's `-xr -p 7.4` writes zero
charges).

Every `--search` runs with every `--scoring`. Each port is parity-checked against its own upstream oracle (its native search × scoring pairing); **cross-combinations** (e.g. `--search gwo --scoring vinardo`) run cleanly but are experimental.

## Build

Needs Linux, a C++14 compiler, CMake, Boost and Eigen (3.3.9 for `empso`, matching its oracle; see `environment-legacy.yml`). Python ≥ 3.10;
the editable install below includes the runtime dependencies (PyYAML, NumPy) and pytest. (Install from a source checkout, or set `VINAVERSE_ROOT` and `VV_CORE` if running outside the checkout.)

```bash
git clone https://github.com/CinarogluLab/VinaVerse
cd VinaVerse
git submodule update --init
pip install -e ".[test]"
make core                      # -> build/core/bin/vv_core
export PATH="$PWD/build/core/bin:$PATH"  # makes the vv_core examples runnable
```

Submodules are initialised non-recursively because GlycoTorchVina has a nested submodule with no URL.

`VV_EIGEN_DIR` overrides the Eigen include directory (containing `Eigen/Dense`). Otherwise the build uses
conda's `vz-legacy/include/eigen3` if available, then `/usr/include/eigen3`; `empso` parity expects Eigen 3.3.9.
`BOOST_ROOT` selects a Boost installation prefix (defaults to `CONDA_PREFIX` when set, otherwise system Boost).
For example: `VV_EIGEN_DIR=/path/to/eigen3 BOOST_ROOT=/path/to/boost make core`.

The upstream programs live in `engines/` as pinned git submodules and are **never edited**; source fixes are patches
in `recipes/<engine>/*.patch`, one per concern. To build an original program as a reference oracle:

```bash
make oracle ENGINE=gwovina     # -> build/gwovina/bin/gwovina
```

Some oracles are Vina 1.1.2-era and need an older Boost (1.67) and Eigen 3.3.9.

## Tests

```bash
make core                     # required first: most of the default suite exercises vv_core
pytest -q                     # NumPy references, parsers, registry, core score_only checks
pytest -q -m oracle           # + the original programs: make oracle ENGINE=<name>
pytest -q -m parity           # vv_core vs every oracle, several seeds each (slow, ~1 h)
```

The default suite needs the submodules checked out (several tests read constants and reference outputs straight out
of the upstream sources) and `make core` built — the tests that call `vv_core`, `test_dkoes` and `test_vinacarb`
are not behind the `oracle` marker, which covers only the original programs. With both in place the default suite
is 121 passed, 2 skipped.

## Reproducibility

- Energies in kcal/mol, distances in Å, `--size_*` in Å (not grid points).
- Same seed and same build give identical output; independent-chain searches are deterministic across `--cpu` (shared-history `qvinaw` and shared-RNG `firefly` interleave non-deterministically for `--cpu > 1`, so `--cpu 1` is the reference setting).
- `--max_evals` (soft per-task evaluation limit supported by all search methods) and `--mc_steps` make budget-matched comparisons possible: methods should not be compared on wall time alone. `VINA_EVAL_AUDIT=1` makes a run report its energy and gradient evaluations.
- Several oracles are patched to take `--seed` instead of seeding from the clock
  (`recipes/*/seed-from-rng.patch`); the ports reproduce that patched behaviour, as recorded in each port's header.




## CLI & Benchmarks

```bash
vv registry check                                              # validate engines.yaml
vv bench run --methods mc,gwo --seeds 1,2,3 --jobs 4 out.jsonl # run core vs oracle benchmark
vv bench report out.jsonl                                      # paired success-rate report
```

Benchmarking requires RDKit (`pip install -e ".[bench]"`), and PoseBusters preparation requires Meeko + RDKit (`pip install -e ".[prep]"`).

## Licensing — read before redistributing

`core/` is a modified AutoDock Vina 1.2.7 and carries Apache-2.0 (`core/LICENSE`, `core/NOTICE`).
The upstream programs in `engines/` are pinned git submodules (plus sha256-pinned tarballs/binaries for PSOVina, PSOVina2LS, and Lin_F9 fetched at oracle build time): their code is **not** redistributed here, and each keeps its own license. Those licenses are not uniform:

- **Apache-2.0**: AutoDock Vina, QuickVina / QuickVina-W, idock, Vina-ACO, vinaXB, vinaSH, Vina-Carb,
  GlycoTorch-Vina.
- **GPL-2.0**: smina.
- **GPL-3.0**: Lin_F9 (prebuilt oracle binary fetched at build time; never copied into `core/`).
- **CBBio open-source license** (University of Macau): PSOVina, PSOVina2LS, GWOVina, FireflyVina2LS. It requires
  citation and attribution, requires the license file to be retained on redistribution, and **does not permit
  commercial use**.
- **No license stated**: RDPSOVina, MPSOVina, EMPSOVina, FWAVina, AutoDock Koto, mvina.

No upstream code is copied into `core/`. Every port is written against the project's own Vina 1.2.7 API in its own
style; a line-level comparison of each port with the corresponding upstream files finds no shared implementation. The smina-derived scoring functions (`dkoes_scoring`,
`dkoes_fast`, `vinardo_smina`) were written from smina's published form and constants and validated against the
smina binary.

What the ports *do* reproduce deliberately is the **numerical behaviour** of the original, including its quirks and
bugs, because that is what makes them comparable to it — and that behaviour was established by reading the upstream
source, not only its paper. For the methods whose upstream carries the CBBio non-commercial license or **no license
at all**, whether such a re-implementation is a derivative work is a judgement this repository cannot make for you.

## Citing

Cite **the original method's paper** (each is listed with its DOI in `engines.yaml`) alongside AutoDock Vina:

- Trott O., Olson A. J. *J. Comput. Chem.* **31**, 455–461 (2010).
- Eberhardt J., Santos-Martins D., Tillack A. F., Forli S. *J. Chem. Inf. Model.* **61**, 3891–3898 (2021).
