# Benchmarks & CLI (`vv`)

VinaVerse ships a Python CLI (`vv`) for validating the engine registry and running paired core-vs-oracle benchmarks.

## Commands

```bash
# Validate engines.yaml metadata and schema
vv registry check

# Run a core-vs-oracle benchmark across seeds
vv bench run --methods mc,gwo --seeds 1,2,3 --jobs 4 out.jsonl

# Print paired success-rate report
vv bench report out.jsonl
```

### Optional Extras

```bash
pip install -e ".[bench]"   # RDKit for RMSD evaluation
pip install -e ".[prep]"    # Meeko + RDKit for PoseBusters preparation
```

## Evaluation Auditing & Budget Matching

Methods should be compared at matched evaluation budgets rather than wall time alone:

- Pass `--max_evals N` to enforce a soft per-task evaluation limit across all search algorithms.
- Set `VINA_EVAL_AUDIT=1` in the environment to print exact energy and gradient evaluation counts for every docking run.
