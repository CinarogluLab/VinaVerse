# VinaVerse

**The AutoDock Vina family of docking methods in one engine, each port checked against the original program.**

Dozens of programs fork AutoDock Vina to introduce a new **search algorithm** (particle swarm, grey wolf, fireworks, differential evolution, ant colony, search-history pruning) or a new **scoring function** (halogen bonds, sulfur σ-holes, carbohydrate torsions, re-fitted weights). Because each ships as a separate fork of an older Vina release, fair head-to-head comparison is difficult.

`vv_core` merges them into a single binary built on **AutoDock Vina 1.2.7** where `--search` and `--scoring` are selected independently:

```bash
vv_core --receptor rec.pdbqt --ligand lig.pdbqt \
        --center_x 15.2 --center_y 53.9 --center_z 16.9 \
        --size_x 20 --size_y 20 --size_z 20 --seed 42 \
        --search gwo --scoring vinardo --out poses.pdbqt
```

## Highlights

- **16 search algorithms** (`mc`, `aco`, `qvina2`, `qvinaw`, `gwo`, `pso`, `pso2ls`, `rdpso`, `mpso`, `empso`, `fwa`, `fwa_fixed`, `koto`, `firefly`, `firefly_fixed`, `idock`).
- **13 scoring functions** (`vina`, `vinardo`, `ad4`, `vinardo_smina`, `mvina`, `dkoes_scoring`, `dkoes_fast`, `glycotorch`, `vina_carb`, `vina_xbsh`, `vina_xb`, `vinaSH`, `lin_f9`).
- **Orthogonal combinations:** Every `--search` runs with every `--scoring` (native pairings are parity-checked against upstream oracles; cross-combinations run cleanly for experimentation).
- **Budget-matched benchmarking:** Supports `--max_evals`, `--mc_steps`, and `VINA_EVAL_AUDIT=1` so methods are compared on evaluation budgets, not just wall time.
- **Companion optimizer:** Use [VinaPick](https://cinaroglulab.github.io/VinaPick/) to automatically select the best `--search × --scoring` configuration for your target.
