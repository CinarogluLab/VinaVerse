# Build & Installation

## Requirements

- Linux with a **C++14** compiler
- **CMake**, **Boost**, and **Eigen** (Eigen 3.3.9 for `empso` oracle parity; see `environment-legacy.yml`)
- **Python ≥ 3.10**

## Build `vv_core`

```bash
git clone https://github.com/CinarogluLab/VinaVerse.git
cd VinaVerse
git submodule update --init
pip install -e ".[test]"
make core                               # -> build/core/bin/vv_core
export PATH="$PWD/build/core/bin:$PATH"
```

!!! note "Submodule initialization"
    Initialize submodules **non-recursively** (`git submodule update --init`) because `GlycoTorchVina` contains a nested submodule with no URL.

### Custom Boost / Eigen Paths

```bash
VV_EIGEN_DIR=/path/to/eigen3 BOOST_ROOT=/path/to/boost make core
```

## Building Reference Oracles

Upstream programs live unmodified in `engines/` as pinned git submodules, with minimal build/seed patches in `recipes/<engine>/*.patch`:

```bash
make oracle ENGINE=gwovina    # -> build/gwovina/bin/gwovina
```

## Running Tests

```bash
make core                     # required first
pytest -q                     # default suite (121 passed, 2 skipped)
pytest -q -m oracle           # includes upstream oracle binaries
pytest -q -m parity           # vv_core vs every oracle across multiple seeds (~1 h)
```
