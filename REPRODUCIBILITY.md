# Reproducibility Guide

Paper 2: Polymorphic response manifolds in minimal open quantum transducers

---

## Overview

All simulation outputs are pre-computed and included in this package (`data/npz/`,
`data/csv/`, `figures/`). You do not need to rerun any simulation to use the data.

The `src/` directory contains the complete original source code. The runner scripts
use hardcoded paths referencing the original workspace layout (`results_v3/`, `docs_v3/`,
`figures_v3/`) and are invoked via Python module syntax from the original project root.
They cannot be run as standalone scripts from this release package directory. This is
intentional — the code is preserved exactly as run, and the pre-computed data products
are included.

---

## Step 1: Verify package integrity (recommended)

```bash
cd release_paper2/

# SHA-256 verification of all included data, code, and documents:
sha256sum -c SHA256SUMS.txt

# Or use the convenience wrapper (reads all NPZ files, writes logs/):
python3 src/run_all_paper2.py --from-existing
```

All 116 hashed files should return OK. Any FAILED line indicates modification
or download corruption.

---

## Step 2: Inspect the data

All numerical data is in standard formats:

```python
import numpy as np

# Load any NPZ file:
d = np.load("data/npz/exp1_baseline.npz", allow_pickle=True)
print(dict(d).keys())

# Load any CSV file:
import pandas as pd
df = pd.read_csv("data/csv/strict_top20_candidates.csv")
print(df.head())
```

See `DATA_DICTIONARY.md` for definitions of all arrays, columns, and parameter symbols.

---

## Step 3: Full recomputation (advanced)

### Environment setup

```bash
# Requires Python 3.11 (tested on 3.11.14; Python 3.10+ should work)
python3 --version                  # confirm ≥ 3.10

python3 -m venv venv
source venv/bin/activate           # Windows: venv\Scripts\activate
pip install -r requirements.txt
```

### Automated run (all tracks)

The convenience wrapper sets up the required module layout and runs all tracks
in order, skipping any track whose output NPZ files are already present:

```bash
python3 src/run_all_paper2.py --full          # all 7 tracks
python3 src/run_all_paper2.py --full --tracks 1 2   # specific tracks only
python3 src/run_all_paper2.py --full --dry-run      # preview steps without executing
```

Logs are written to `logs/full_run_<timestamp>.log`.

### Per-track manual commands

If you prefer to run tracks individually, the wrapper performs the following
setup step once (required before running any track manually):

```bash
# One-time setup: create directory layout and module structure
mkdir -p results_v3/toy_yield_transducer results_v3/toy_3d_geometry docs_v3 figures_v3
mkdir -p src/v3
cp src/*.py src/v3/
touch src/__init__.py src/v3/__init__.py
```

Then invoke each track in order from this directory:

```bash
# Track 1 — 1D toy yield-transducer (< 5 minutes)
python3 -m src.v3.run_toy_yield_transducer

# Track 2 — Initial 3D geometry scan: Model A + B (minutes to hours)
python3 -m src.v3.run_toy_3d_geometry

# Track 3 — Strict 1D re-analysis (< 5 minutes)
python3 -m src.v3.run_strict_1d_reanalysis

# Track 4 — 2D morphology atlas (30–90 minutes)
python3 -m src.v3.run_morphology_atlas

# Track 5 — Chiral topology test (< 10 minutes)
python3 -m src.v3.run_chiral_topology_test

# Track 6 — Focused cleanup and refined 2D maps (< 10 minutes)
python3 -m src.v3.run_focused_cleanup

# Track 7 — Polymorphic audit + Model A extended scan (2–6 hours, 729 combos)
python3 -m src.v3.run_polymorphic_audit
```

**Note on hardcoded paths:** The runner scripts write outputs to `results_v3/`,
`docs_v3/`, and `figures_v3/` relative to the current working directory. Run all
commands from the `release_paper2/` root as shown above.

Total wall time: 4–12 hours on a 6–8 core machine. Track 7 dominates.

---

## Numerical reproducibility notes

- All computations are deterministic given the same parameter grids.
- The Fibonacci-sphere orientation grid (`orientation_grid.py`) uses an analytic
  formula; it is identical across platforms.
- NumPy array values may differ in the last 1–2 ULP across architectures (x86-64 vs ARM)
  due to floating-point non-associativity in BLAS routines. This does not affect
  classification outcomes.
- Figure PNG pixel values may differ if matplotlib version differs from the reference
  (3.10.9). All structural and numerical content will be equivalent.

---

## Known open issues

See `manuscript_support/PAPER2_RAW_RESULTS_DIGEST.md` Sections E and F for a full
enumeration of ambiguous results and unsafe claims. No additional computation is needed
to reproduce the existing figures and tables; the data is complete.

---

## System requirements

- Python 3.11 (tested on 3.11.14; Python 3.10+ should work)
- RAM: ≥ 2 GB for data inspection; ≥ 8 GB for full recomputation
- See `requirements.txt` for pinned package versions
- See `system_info.txt` for the reference platform
