# Polymorphic response manifolds in minimal open quantum transducers

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.20058139.svg)](https://doi.org/10.5281/zenodo.20058139)

Reproducibility package for the Paper 2 computational evidence base.

**Author:** Andrei-Sebastian Ursachi  
**ORCID:** 0009-0002-6114-5011  
**Repository:** https://github.com/ExeqTer91/qbt-polymorphic-transducers  
**Version:** v1.0.1  
**Date:** 2026-05-06  
**DOI:** [10.5281/zenodo.20058139](https://doi.org/10.5281/zenodo.20058139)

---

## Overview

This package contains all simulation code, numerical data, and figures supporting the
computational study of polymorphic response manifolds in minimal open quantum transducers.
The work examines how small open quantum systems with different internal geometries — a
simple 1D yield transducer, a 4-state tensor model (Model A), and a 5-state helix/ring
model (Model B) — produce qualitatively different response morphologies across parameter
space when acting as quantum-biological transducers.

All computations are complete. No new simulations are needed to reproduce the tables and
figures from existing `.npz` data files. The `--from-existing` mode of `src/run_all_paper2.py`
regenerates all outputs without recomputation.

---

## Repository structure

```
release_paper2/
├── src/                        # All simulation and analysis code
│   ├── toy_yield_transducer.py       # 4-state 1D toy model (Track 1)
│   ├── run_toy_yield_transducer.py   # Runner: toy yield experiments
│   ├── toy_3d_geometry.py            # Model A + B core physics
│   ├── run_toy_3d_geometry.py        # Runner: initial 3D geometry scan
│   ├── run_strict_1d_reanalysis.py   # Runner: strict re-rank (Task #13)
│   ├── run_morphology_atlas.py       # Runner: 2D morphology atlas (Task #14)
│   ├── run_focused_cleanup.py        # Runner: focused cleanup (Task #15)
│   ├── run_polymorphic_audit.py      # Runner: polymorphic audit (Task #16)
│   ├── run_chiral_topology_test.py   # Runner: chiral topology test
│   ├── orientation_grid.py           # Fibonacci sphere orientation grid
│   └── run_all_paper2.py             # Convenience wrapper (all tracks)
├── data/
│   ├── npz/                    # 19 NumPy NPZ data files
│   └── csv/                    # 26 CSV tabular data files
├── figures/                    # 24 PNG + 1 TIFF publication-quality figures (25 total)
├── reports/                    # 7 detailed computation reports (Markdown)
├── manuscript_support/         # Evidence digest, compute status, claim-audit docs
├── raw_archives/               # 5 per-task ZIP/tar raw output archives
├── logs/                       # Run logs (generated during recomputation)
├── README.md                   # This file
├── REPRODUCIBILITY.md          # Exact commands to reproduce all outputs
├── DATA_DICTIONARY.md          # Definitions for all data files and symbols
├── CLAIM_AUDIT.md              # Evidence-grounded claim audit table
├── FILE_MANIFEST.md            # Complete file listing with roles
├── SHA256SUMS.txt              # SHA-256 hashes of all package files
├── CITATION.cff                # Machine-readable citation metadata
├── .zenodo.json                # Zenodo deposition metadata
├── LICENSE                     # MIT license (code)
└── LICENSE-DATA                # CC-BY-4.0 license (data and figures)
```

---

## Models

### 1D yield-transducer (Track 1)

A minimal 4-state Lindblad model with coherent internal dynamics:

```
H = (Δ/2)σ_z + g(θ)σ_x,   g(θ) = g₀(1 + ε·cos θ)
```

Irreversible product-channel readout with rates k_S, k_T. Response anisotropy
`α(u) = max_θ Y_S − min_θ Y_S` is scanned over `u = log₁₀(k_S/k_T) ∈ [−4, 4]`
using a Fibonacci-sphere orientation grid (N=100).

### Model A — tensor-only transducer (d=4)

4-state open quantum transducer with tensor yield readout. Parameters:
`(Δ₀, gx₀, gy₀, dz, ax, ay)`. Grid: 162 combos (Tasks #9, #13, #14) and 729 combos
in an extended ax scan (Task #16). Haberkorn 2D linear solve.

In the 162-combo grid (ax ≤ 0.5), Model A produced monotonic saturation and
orientation-address dominant morphologies. In the extended 729-combo scan (Task #16),
Model A showed localized interior peaks in 64/729 combinations (ax > 0.5 region);
these cases are documented but require further inspection before manuscript claims.

### Model B — helix/ring transducer (d=5)

5-state open quantum transducer with helix and ring topologies. Parameters:
`(t, η, φ, pitch, χ)`. Grid: 216 combos (54 chain + 162 ring). Model B ring candidates
with nonzero χ produced 34/216 localized interior basins under strict classification
criteria (Tasks #13, #14), consistent across multiple independent runs.

---

## Main outputs

| Output | File | Track |
|---|---|---|
| 1D toy α(u) baseline | `data/npz/exp1_baseline.npz` | Track 1 |
| Model A 1D scan | `data/npz/model_A_tensor_scan.npz` | Task #14 |
| Model B 1D scan | `data/npz/model_B_helix_scan.npz` | Task #14 |
| Strict 1D re-rank (top-20) | `data/npz/strict_rerank_candidates.npz` | Task #13 |
| 2D morphology atlas | `data/npz/morphology_atlas.npz` | Task #14 |
| Refined 2D maps (top-3) | `data/npz/focused_refined_uv_maps.npz` | Task #15 |
| Full polymorphic table (742 rows) | `data/csv/polymorphic_morphology_table.csv` | Task #16 |
| Model A extended scan | `data/npz/model_A_hidden_audit.npz` | Task #16 |
| Unified phase diagram | `figures/polymorphic_phase_diagram.png` | Task #16 |
| Chi handedness decomposition | `figures/focused_orientation_handedness.png` | Task #15 |

---

## How to reproduce

See `REPRODUCIBILITY.md` for the complete instructions. Quick start:

```bash
python3 -m venv venv && source venv/bin/activate
pip install -r requirements.txt

# Regenerate tables and figures from existing data (no recomputation):
python3 src/run_all_paper2.py --from-existing

# Full recomputation (slow; hours of wall time):
python3 src/run_all_paper2.py --full
```

---

## Data dictionary

See `DATA_DICTIONARY.md` for definitions of all NPZ arrays, CSV columns, parameter
symbols, and morphology class labels.

---

## Claim-audit philosophy

All claims in this package have been audited against the numerical evidence in
`CLAIM_AUDIT.md`. Claims are rated Safe / Cautious / Unsafe based on the supporting
evidence files. Unsafe claims are explicitly listed with the forbidden phrasing.

See `CLAIM_AUDIT.md` for the full per-claim table including safe and unsafe wording for each rated claim.

---

## Citation

If you use this code or data, please cite:

```
Ursachi, A.-S. (2026). Polymorphic response manifolds in minimal open quantum
transducers — computational reproducibility package (v1.0.0).
GitHub: https://github.com/ExeqTer91/qbt-polymorphic-transducers
```

See `CITATION.cff` for machine-readable citation metadata.

---

## License

**Code** (`src/`): MIT License. See `LICENSE`.

**Data and figures** (`data/`, `figures/`): CC-BY-4.0. See `LICENSE-DATA`.

When reusing data or figures, attribution to the author and a link to this repository
are required under the CC-BY-4.0 terms.

---

## Related work

Paper 1 (radical-pair mechanism, PCCP): DOI 10.5281/zenodo.20046997

---

## Contact

Andrei-Sebastian Ursachi  
ORCID: 0009-0002-6114-5011  
GitHub: https://github.com/ExeqTer91
