# Paper 2 Compute Status

Generated: 2026-05-06
Status categories: completed / partially completed / absent / needs inspection / needs rerun

---

## Overview

Four computational tracks feed the Paper 2 evidence package. This document summarizes what
ran, what files were produced, and what remains open. No conclusions are drawn about results.

---

## Track 1: Toy Yield-Transducer (Task #5 / src/v3/toy_yield_transducer.py)

**Status: completed**

All six preflight tests passed. All experiments ran to completion with numerical closure
checks recorded.

### Files present

| File | Path | Description |
|---|---|---|
| `preflight.npz` | `data_npz/` | All 6 preflight test results |
| `exp1_baseline.npz` | `data_npz/` | Baseline α(u) response curve |
| `exp2_scaling.npz` | `data_npz/` | Absolute-rate scaling collapse test |
| `exp3_controls.npz` | `data_npz/` | Structural controls (g₀=0, ε=0, Δ=0) |
| `exp4_noise.npz` | `data_npz/` | Noise-channel (dephasing, flip-flop) |
| `exp5_ensemble.npz` | `data_npz/` | Structured ensemble (σ-grid, N-grid) |
| `exp6_old_toy_ensemble.npz` | `data_npz/` | Old reversible toy comparison |
| `TOY_YIELD_TRANSDUCER_REPORT.md` | `reports/` | Full validation report |
| `TOY_YIELD_PREFLIGHT.md` | `reports/` | Preflight summary |
| `figure_5_toy_yield_transducer.png/.tif` | `figures/` | Main figure |
| `toy_yield_preflight.png` | `figures/` | Preflight figure |

### Known issues

- The 1D toy response showed u* at the boundary of the scan grid (boundary shelf in 1D
  projection); this motivated the 3D geometry work. No interior 1D basin found for this model.
- Rate-scaling collapse reported as "SUPPORTED" (RMS < 0.1 for λ=10), but λ=0.1 shows
  larger deviation (RMS=0.066). Both sides of the collapse test should be reviewed before
  any collapse claim is made in the manuscript.

---

## Track 2: Task #14 — 3D Geometry Morphology Atlas (src/v3/run_morphology_atlas.py)

**Status: completed**

Full 2D ratio-space morphology atlas run. Model A: 162 combos. Model B: 216 combos (54 chain
+ 162 ring). 10 candidates scanned in 2D (u,v) space.

### Files present

| File | Path | Description |
|---|---|---|
| `model_A_tensor_scan.npz` | `data_npz/` | All Model A 1D scan results |
| `model_B_helix_scan.npz` | `data_npz/` | All Model B 1D scan results |
| `morphology_atlas.npz` | `data_npz/` | Full atlas (morphology per candidate) |
| `morphology_all_curves.csv` | `data_csv/` | All curve metrics |
| `topology_phase_counts.csv` | `data_csv/` | Topology / chi phase distribution |
| `uv_phase_maps.npz` | `data_npz/` | 2D ratio-space heatmaps (10 candidates) |
| `uv_component_metrics.csv` | `data_csv/` | Connected component metrics |
| `orientation_map_summary.csv` | `data_csv/` | Orientation map summary |
| `ensemble_morphology_distribution.csv` | `data_csv/` | Ensemble results |
| `matched_controls_metrics.csv` | `data_csv/` | Matched mechanistic controls |
| `TOY_3D_GEOMETRY_MORPHOLOGY_ATLAS.md` | `reports/` | Atlas report |
| `morphology_atlas_summary.png` | `figures/` | Atlas overview figure |
| `model_A_best_candidates.png` | `figures/` | Model A candidates figure |
| `model_B_best_candidates.png` | `figures/` | Model B candidates figure |
| `topology_phase_summary.png` | `figures/` | Phase distribution figure |
| `alpha_uv_heatmaps_top_candidates.png` | `figures/` | 2D heatmaps figure |

### Known issues

- 63/216 Model B combos were classified NUMERICAL FAILURE in the original atlas run due to
  a strict trace threshold (1e-12). Task #15 focused cleanup reclassified many of these as
  MULTI-PEAK STRUCTURE under a corrected threshold.
- 2D components at 50% threshold were predominantly BOUNDARY MANIFOLD; no closed interior
  2D basin was confirmed in the atlas scan for the top localized candidates.

**Also present (chiral topology test, run alongside atlas):**

| File | Path |
|---|---|
| `chiral_topology_test.npz` | `data_npz/` |
| `chiral_topology_all_arms.csv` | `data_csv/` |
| `chiral_topology_ensemble.csv` | `data_csv/` |
| `chiral_topology_handedness.csv` | `data_csv/` |
| `chiral_topology_evidence_table.csv` | `data_csv/` |
| `chiral_topology_test_summary.png` | `figures/` |
| `chiral_topology_2d_heatmaps.png` | `figures/` |

---

## Track 3: Task #15 — Focused Cleanup (src/v3/run_focused_cleanup.py)

**Status: completed**

Three diagnostic gaps from Task #14 addressed: chi=0 reclassification, refined 2D alpha(u,v)
maps (161×121 grid), and handedness orientation-address analysis.

### Files present

| File | Path | Description |
|---|---|---|
| `focused_cleanup_metrics.csv` | `data_csv/` | Per-candidate chi variant metrics |
| `focused_cleanup_metrics.npz` | `data_npz/` | NPZ version |
| `focused_refined_uv_maps.npz` | `data_npz/` | Refined 161×121 2D maps for top 3 candidates |
| `focused_uv_component_metrics.csv` | `data_csv/` | Connected component analysis of refined maps |
| `focused_orientation_handedness.csv` | `data_csv/` | +chi vs -chi handedness decomposition |
| `focused_cleanup_run.log` | `notes/` | Run log |
| `TOY_3D_GEOMETRY_FOCUSED_CLEANUP.md` | `reports/` | Focused cleanup report |
| `focused_chi0_controls.png` | `figures/` | chi=0 vs ±chi comparison |
| `focused_refined_uv_maps.png` | `figures/` | Refined 2D maps |
| `focused_orientation_handedness.png` | `figures/` | Handedness decomposition |

### Known issues

- All three top candidates show BOUNDARY MANIFOLD components at 50% threshold in refined 2D
  maps. The key question — whether any connected interior 2D basin exists above threshold —
  remains open.
- chi=0 reclassification depended on relaxing the trace threshold from 1e-12 to 1e-9
  (informational). This reclassification should be noted explicitly in any manuscript claim.
- 5-site ring sanity check was run for idx=155 only; no systematic N-site study.

---

## Track 4: Task #16 — Polymorphic Response Manifold Audit + Model A Hidden Audit (src/v3/run_polymorphic_audit.py)

**Status: completed** (as a single combined run)

Note: `MODEL_A_TENSOR_HIDDEN_AUDIT.md` as a standalone report **does not exist**. The Model A
hidden audit results are embedded in `POLYMORPHIC_RESPONSE_MANIFOLD_AUDIT.md` (sections 1–4).

### Files present

| File | Path | Description |
|---|---|---|
| `polymorphic_morphology_table.csv/.npz` | `data_csv/`, `data_npz/` | Full 742-row morphology table (Model A + B + toy) |
| `polymorphic_uv_maps.npz` | `data_npz/` | 2D ratio-space maps for polymorphic candidates |
| `polymorphic_uv_component_metrics.csv` | `data_csv/` | Component analysis of 2D maps |
| `polymorphic_orientation_address.csv` | `data_csv/` | Orientation-address diagnostics |
| `polymorphic_matched_controls.csv` | `data_csv/` | Equal-sinks and one-sink-removed controls |
| `polymorphic_ensemble_morphology_distribution.csv` | `data_csv/` | Ensemble morphology fractions |
| `model_A_hidden_audit.csv/.npz` | `data_csv/`, `data_npz/` | Model A tensor-only extended scan |
| `model_A_hidden_uv_maps.npz` | `data_npz/` | Model A 2D maps for top tensor-only candidates |
| `model_A_hidden_uv_component_metrics.csv` | `data_csv/` | Component metrics for Model A hidden maps |
| `model_A_stress_test.csv` | `data_csv/` | Model A stress test results |
| `POLYMORPHIC_RESPONSE_MANIFOLD_AUDIT.md` | `reports/` | Full audit report |
| `polymorphic_phase_diagram.png` | `figures/` | Unified phase diagram (A + B) |
| `polymorphic_uv_heatmaps.png` | `figures/` | 2D heatmaps |
| `polymorphic_orientation_maps.png` | `figures/` | Orientation-address maps |
| `morphology_transition_maps.png` | `figures/` | Topology/chirality phase transitions |
| `model_A_hidden_uv_maps.png` | `figures/` | Model A 2D maps |

### Model A Hidden Audit report

`MODEL_A_TENSOR_HIDDEN_AUDIT.md` as a standalone file: **absent**. The equivalent content
is in `POLYMORPHIC_RESPONSE_MANIFOLD_AUDIT.md` sections 1–4, which cover Model A 1D
morphology, Model A 2D ratio-space maps, and ensemble results.

### Known issues

- Model A showed LOCALIZED INTERIOR PEAK in 64/729 combos in the extended scan. This
  contradicts the earlier raw report which stated 0 interior basins for the Task #9 grid.
  The extended grid in Task #16 covers additional ax ranges and parameter combinations.
  These new localized cases require inspection before any Model A claim is made.
- "No global absence claim should be made for Model A" is a firm conclusion from the
  polymorphic audit.
- 2D connected components at threshold=0.25 are all BROAD 2D RIDGE across Model A and B
  maps; no CONNECTED 2D INTERIOR was observed in the polymorphic audit scan.

---

## Track 5: Strict 1D Re-analysis (Task #13 / src/v3/run_strict_1d_reanalysis.py)

**Status: completed**

Applied stricter 6-category classifier to the Task #9 raw results. 34/216 Model B combos
classified as LOCALIZED INTERIOR BASIN (all ring, all non-zero chi). 0 Model A localized.

### Files present

| File | Path |
|---|---|
| `strict_all_candidates_metrics.csv` | `data_csv/` |
| `strict_top20_candidates.csv` | `data_csv/` |
| `strict_ensemble_metrics.csv` | `data_csv/` |
| `strict_matched_controls.csv` | `data_csv/` |
| `strict_rate_scaling_metrics.csv` | `data_csv/` |
| `strict_rerank_candidates.npz` | `data_npz/` |
| `strict_reanalysis_run.log` | `notes/` |
| `TOY_3D_GEOMETRY_STRICT_RERANK.md` | `reports/` |
| `strict_localized_candidates.png` | `figures/` |
| `strict_chain_vs_ring.png` | `figures/` |
| `strict_chi_handedness.png` | `figures/` |
| `strict_rate_scaling_curves.png` | `figures/` |

---

## Summary Table

| Track | Status | Key finding | Missing |
|---|---|---|---|
| Toy yield-transducer | completed | 1D boundary shelf; ensemble robust | exp5_ensemble.npz needs verification |
| Task #14 morphology atlas | completed | 34/216 Model B localized; Model A 0/162 | None |
| Task #15 focused cleanup | completed | chi=0 reclassified; 2D maps refined; all boundary-touching | None |
| Task #16 polymorphic audit | completed | Model A has localized cases in extended scan; MODEL_A_TENSOR_HIDDEN_AUDIT.md absent as standalone | Standalone Model A report |
| Task #13 strict re-rank | completed | 34 localized (all ring, chi≠0) | None |
